#!/usr/bin/env python3

import argparse
from datetime import datetime
import gzip
import re
import sys
import statistics
from collections import Counter


## Docs

# Field	Rule of consensus
# GT	Genotype majoritaire ; tie = ./.
# AD	Value from the caller with the highest DP depth
# PL	Value from the first caller with a valid GT and available PL, prioritizing highest depth
# DP	Median
# GQ	Maximum
# AF, VAF	Median
# Other numeric fields	Median, component-wise for vectors
# Other textual fields	Majority value; tie = first best encountered value


# ------------------------------------------------------------
# File handling
# ------------------------------------------------------------


def open_vcf(path, mode="rt"):
    """Open plain-text or gzip-compressed VCF."""
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


# ------------------------------------------------------------
# Header handling
# ------------------------------------------------------------


def parse_format_header(metadata):
    """
    Extract FORMAT definitions:
    ID -> original metadata line, Number, Type.
    """
    definitions = {}

    for line in metadata:
        if not line.startswith("##FORMAT=<"):
            continue

        content = line.strip()

        # Extract the content between < and >
        match = re.match(r"##FORMAT=<(.*)>$", content)

        if not match:
            raise ValueError(f"[{log_time()}] ERROR| Invalid FORMAT definition: {line}")

        attributes = match.group(1)

        # Extract ID, Number and Type independently.
        # This also handles commas inside quoted Description values.
        id_match = re.search(r"(?:^|,)ID=([^,]+)", attributes)
        number_match = re.search(r"(?:^|,)Number=([^,]+)", attributes)
        type_match = re.search(r"(?:^|,)Type=([^,]+)", attributes)

        if not (id_match and number_match and type_match):
            raise ValueError(
                f"[{log_time()}] ERROR| Impossible to read FORMAT : {line}"
            )

        field_id = id_match.group(1).strip()
        number = number_match.group(1).strip()
        field_type = type_match.group(1).strip()

        if field_id in definitions:
            raise ValueError(
                f"[{log_time()}] ERROR| Duplicate FORMAT definition: {field_id}"
            )

        definitions[field_id] = {
            "line": line,
            "number": number,
            "type": field_type,
        }

    return definitions


def sanitize_name(name):
    """Make a caller name suitable for a FORMAT field suffix."""
    name = re.sub(r"[^A-Za-z0-9_]", "_", name)
    name = re.sub(r"_+", "_", name)
    return name.strip("_") or "caller"


def make_caller_ids(sample_names):
    """Create unique suffixes for caller-specific FORMAT fields."""
    result = []
    used = set()

    for sample in sample_names:
        base = sanitize_name(sample)
        candidate = base
        index = 2

        while candidate in used:
            candidate = f"{base}_{index}"
            index += 1

        used.add(candidate)
        result.append(candidate)

    return result


def make_caller_format_definition(field, caller_id, definition):
    """Create a FORMAT definition for a transposed caller-specific field."""
    new_id = f"{field}__{caller_id}"

    number = definition["number"]
    field_type = definition["type"]

    description = f"Original FORMAT field {field} from caller {caller_id}"

    return (
        f"##FORMAT=<ID={new_id},Number={number},"
        f'Type={field_type},Description="{description}">'
    )


# ------------------------------------------------------------
# FORMAT value handling
# ------------------------------------------------------------


def parse_sample_values(format_keys, sample_string):
    """Convert one sample column into a dictionary."""
    values = sample_string.split(":")
    result = {}

    for i, key in enumerate(format_keys):
        result[key] = values[i] if i < len(values) else "."

    return result


def is_missing(value):
    return value in (None, "", ".")


def parse_numeric_vector(value):
    """Parse a scalar or comma-separated numeric vector."""
    if is_missing(value):
        return None

    parts = value.split(",")
    result = []

    for part in parts:
        if is_missing(part):
            result.append(None)
            continue

        try:
            result.append(float(part))
        except ValueError:
            return None

    return result


def format_number(value, field_type):
    """Format a numeric consensus according to the VCF field type."""
    if value is None:
        return "."

    if field_type == "Integer":
        return str(int(round(value)))

    return format(value, ".8g")


def median_vector(values, field_type):
    """
    Calculate a component-wise median.
    Missing values are ignored independently for each component.
    """
    vectors = [vector for vector in values if vector is not None]

    if not vectors:
        return "."

    max_length = max(len(vector) for vector in vectors)
    output = []

    for index in range(max_length):
        component_values = [
            vector[index]
            for vector in vectors
            if index < len(vector) and vector[index] is not None
        ]

        if not component_values:
            output.append(".")
        else:
            median = statistics.median(component_values)
            output.append(format_number(median, field_type))

    return ",".join(output)


# ------------------------------------------------------------
# GT consensus
# ------------------------------------------------------------


def normalize_gt(gt):
    """
    Normalize an unphased genotype for voting.

    1/0 and 0/1 are considered equivalent.
    Missing genotypes are ignored (e.g., "./.", ".|.", ".").
    Wild-type genotypes are also ignored (e.g., "0/0", "0|0").
    """

    if is_missing(gt) or "." in gt:
        return None

    separator = "|" if "|" in gt else "/"
    alleles = gt.split(separator)

    # Ignore if no alleles or contains missing alleles or is homozygous reference and other reference-only genotypes
    if (
        not alleles
        or any(allele == "." for allele in alleles)
        or all(allele == "0" for allele in alleles)
    ):
        return None

    try:
        alleles = sorted(alleles, key=int)
    except ValueError:
        return None

    return tuple(alleles)


def consensus_gt(values):
    """Return the unique majority genotype, or ./."""
    genotypes = []

    for value in values:
        genotype = normalize_gt(value)

        if genotype is not None:
            genotypes.append(genotype)

    if not genotypes:
        return "./."

    counts = Counter(genotypes)
    most_common = counts.most_common()

    if len(most_common) > 1:
        if most_common[0][1] == most_common[1][1]:
            # In case of a tie, return the first encountered best value
            try:
                return next(
                    value
                    for value in values
                    if normalize_gt(value) == most_common[0][0]
                )
            except StopIteration:
                return "./."

    winning_gt = most_common[0][0]
    return "/".join(winning_gt)


# ------------------------------------------------------------
# DP-based selection
# ------------------------------------------------------------


def get_dp(sample):
    """Get a valid DP value from a caller."""
    value = sample.get("DP", ".")

    if is_missing(value):
        return None

    try:
        return float(value)
    except ValueError:
        return None


def select_highest_dp(samples, field, require_valid_gt=False):
    """
    Select a field from the caller with the highest DP.

    Ties are resolved by input caller order.
    """
    candidates = []

    for index, sample in enumerate(samples):
        value = sample.get(field, ".")

        if is_missing(value):
            continue

        if require_valid_gt:
            if normalize_gt(sample.get("GT", ".")) is None:
                continue

        dp = get_dp(sample)

        if dp is None:
            dp = -1

        candidates.append((dp, -index, value))

    if not candidates:
        return "."

    candidates.sort(reverse=True)
    return candidates[0][2]


# ------------------------------------------------------------
# Consensus calculation
# ------------------------------------------------------------


def consensus_field(field, samples, definition):
    """Calculate the consensus for one FORMAT field."""

    values = [sample.get(field, ".") for sample in samples]

    field_type = definition["type"]

    # GT: majority vote
    if field == "GT":
        return consensus_gt(values)

    # AD: use the caller with the highest DP
    if field == "AD":
        return select_highest_dp(samples, "AD")

    # PL: select the PL from the best-covered caller
    # with a valid genotype
    if field == "PL":
        return select_highest_dp(samples, "PL", require_valid_gt=True)

    # GQ: maximum
    if field == "GQ":
        numeric_values = []

        for value in values:
            if is_missing(value):
                continue

            try:
                numeric_values.append(float(value))
            except ValueError:
                continue

        if not numeric_values:
            return "."

        return format_number(max(numeric_values), field_type)

    # Numeric fields: component-wise median
    if field_type in ("Integer", "Float"):
        vectors = [parse_numeric_vector(value) for value in values]

        return median_vector(vectors, field_type)

    # Textual fields: majority vote
    valid_values = list({value for value in values if not is_missing(value)})

    if not valid_values:
        return "."

    counts = Counter(valid_values)
    most_common = counts.most_common()

    if len(most_common) > 1 and most_common[0][1] == most_common[1][1]:
        # In case of a tie, return the first encountered best value
        try:
            return next(value for value in values if value == most_common[0][0])
        except StopIteration:
            return "."

    return most_common[0][0]


# ------------------------------------------------------------
# Include / exclude handling
# ------------------------------------------------------------


def parse_field_list(value):
    if not value:
        return set()

    return {field.strip() for field in value.split(",") if field.strip()}


def select_transposed_fields(all_fields, include_fields, exclude_fields):
    """
    Determine which fields are transposed.

    Consensus calculation is independent of this selection.
    """
    if include_fields is None or include_fields == "" or include_fields == "*":
        selected = set(all_fields)
    else:
        selected = parse_field_list(include_fields)

        unknown = selected - set(all_fields)

        if unknown:
            print(
                f"[{log_time()}] ERROR| Fields unknown in --include-fields : "
                + ", ".join(sorted(unknown))
            )

    if exclude_fields is not None and exclude_fields != "":

        # Handle exclusion of fields specified by the user
        if exclude_fields == "*":
            excluded = set(all_fields)
        else:
            excluded = parse_field_list(exclude_fields)

        unknown = excluded - set(all_fields)

        if unknown:
            print(
                f"[{log_time()}] ERROR| Fields unknown in --exclude-fields : "
                + ", ".join(sorted(unknown))
            )

        selected -= excluded

    return selected


# ------------------------------------------------------------
# Check if any sample has a non-reference genotype
# ------------------------------------------------------------


def has_called_nonreference_gt(samples):
    """
    Return True if at least one caller has a valid,
    called genotype containing a non-reference allele.

    Examples:
        0/0  -> False
        0/1  -> True
        1/1  -> True
        1/2  -> True
        ./.  -> False
        0/.  -> False
    """
    for sample in samples:
        gt = sample.get("GT", ".")

        if is_missing(gt):
            continue

        # Accept phased and unphased genotypes
        alleles = re.split(r"[/|]", gt)

        # Ignore partially missing genotypes
        if not alleles or any(a == "." for a in alleles):
            continue

        try:
            allele_numbers = [int(a) for a in alleles]
        except ValueError:
            continue

        if any(allele > 0 for allele in allele_numbers):
            return True

    return False


# ------------------------------------------------------------
# Main conversion
# ------------------------------------------------------------


def convert_vcf(
    input_path,
    output_path,
    include_fields=None,
    exclude_fields=None,
    output_sample="CONSENSUS",
):

    with open_vcf(input_path, "rt") as infile:

        metadata = []
        header_line = None

        # Read header
        for line in infile:
            if line.startswith("##"):
                metadata.append(line.rstrip("\n"))
                continue

            if line.startswith("#CHROM"):
                header_line = line.rstrip("\n")
                break

            raise ValueError(
                f"[{log_time()}] ERROR| Unexpected line before #CHROM header."
            )

        if header_line is None:
            raise ValueError(f"[{log_time()}] ERROR| #CHROM header not found.")

        header_columns = header_line.split("\t")

        if len(header_columns) < 10:
            raise ValueError(
                f"[{log_time()}] ERROR| VCF must contain at least one sample."
            )

        sample_names = header_columns[9:]

        if len(sample_names) < 1:
            raise ValueError(f"[{log_time()}] ERROR| No samples found.")

        definitions = parse_format_header(metadata)

        if not definitions:
            raise ValueError(
                f"[{log_time()}] ERROR| No FORMAT definitions found in the header."
            )

        all_fields = list(definitions.keys())

        # Determine transposed fields
        selected_fields = select_transposed_fields(
            all_fields, include_fields, exclude_fields
        )

        print(f"[{log_time()}]  INFO| Selected fields: {selected_fields}")

        caller_ids = make_caller_ids(sample_names)

        # Build caller-specific FORMAT definitions
        caller_definitions = []

        for field in all_fields:
            if field not in selected_fields:
                continue

            for caller_id in caller_ids:
                caller_definitions.append(
                    make_caller_format_definition(field, caller_id, definitions[field])
                )

        # print(
        #     f"[{log_time()}]  INFO| Built caller-specific FORMAT definitions: {caller_definitions}"
        # )

        # Check for FORMAT ID collisions
        original_ids = set(definitions.keys())
        new_ids = set()

        for field in selected_fields:
            for caller_id in caller_ids:
                new_id = f"{field}__{caller_id}"

                if new_id in original_ids or new_id in new_ids:
                    raise ValueError(
                        f"[{log_time()}] ERROR| FORMAT name collision: {new_id}"
                    )

                new_ids.add(new_id)

        print(f"[{log_time()}]  INFO| Original fields: {set(original_ids)}")
        print(f"[{log_time()}]  INFO| New fields: {set(new_ids)}")

        print(f"[{log_time()}]  INFO| Starting merge process...")

        # Open output
        with open_vcf(output_path, "wt") as outfile:

            # Preserve original metadata
            for line in metadata:
                outfile.write(line + "\n")

            # Add caller-specific definitions
            for line in caller_definitions:
                outfile.write(line + "\n")

            # Output one sample
            output_header = header_columns[:9] + [output_sample]
            outfile.write("\t".join(output_header) + "\n")

            # Process variants
            for line_number, line in enumerate(infile, start=1):

                if not line.strip():
                    continue

                fields = line.rstrip("\n").split("\t")

                if len(fields) < 10:
                    raise ValueError(
                        f"[{log_time()}] ERROR| Line {line_number}: VCF without sample columns."
                    )

                original_format = fields[8].split(":")

                # Verify that all FORMAT fields are declared
                for field in original_format:
                    if field not in definitions:
                        raise ValueError(
                            f"[{log_time()}] ERROR| Line {line_number}: "
                            f"undeclared FORMAT field: {field}"
                        )

                # Read all callers
                samples = [
                    parse_sample_values(original_format, sample_string)
                    for sample_string in fields[9:]
                ]

                # Skip variants where no caller has a non-reference genotype
                if not has_called_nonreference_gt(samples):
                    continue

                # Calculate consensus for ALL original FORMAT fields
                consensus_values = {}

                for field in original_format:
                    consensus_values[field] = consensus_field(
                        field, samples, definitions[field]
                    )

                # Build output FORMAT
                output_format = list(original_format)

                # Add selected caller-specific fields
                for field in original_format:
                    if field not in selected_fields:
                        continue

                    for caller_id in caller_ids:
                        output_format.append(f"{field}__{caller_id}")

                # Build output sample values
                output_values = [consensus_values[field] for field in original_format]

                # Add original caller values without modification
                for field in original_format:
                    if field not in selected_fields:
                        continue

                    for sample in samples:
                        output_values.append(sample.get(field, "."))

                # Construct output record
                output_fields = fields[:8] + [
                    ":".join(output_format),
                    ":".join(output_values),
                ]

                outfile.write("\t".join(output_fields) + "\n")

# ------------------------------------------------------------
# fatetime
# ------------------------------------------------------------


def log_time():
    return datetime.now().replace(microsecond=0)


# ------------------------------------------------------------
# Command-line interface
# ------------------------------------------------------------


def main():

    parser = argparse.ArgumentParser(
        description=(
            "Combine multiple caller samples into one sample, "
            "with consensus FORMAT fields and optional "
            "caller-specific transposition."
        )
    )

    parser.add_argument(
        "-i", "--input", help="Input multi-sample VCF or VCF.GZ", required=True
    )

    parser.add_argument("-o", "--output", help="Output VCF or VCF.GZ", required=True)

    parser.add_argument(
        "--include-fields",
        default=None,
        help=(
            "Comma-separated FORMAT fields to transpose. "
            "All original fields remain in the consensus."
        ),
    )

    parser.add_argument(
        "--exclude-fields",
        default=None,
        help=(
            "Comma-separated FORMAT fields not to transpose. "
            "All original fields remain in the consensus."
        ),
    )

    parser.add_argument(
        "--output-sample",
        default="CONSENSUS",
        help="Name of the output sample (default: CONSENSUS)",
    )

    args = parser.parse_args()

    # Log
    print(f"[{log_time()}]  INFO| Input VCF: {args.input}")
    print(f"[{log_time()}]  INFO| Output VCF: {args.output}")
    print(f"[{log_time()}]  INFO| Output sample: {args.output_sample}")
    print(f"[{log_time()}]  INFO| Include fields: {args.include_fields}")
    print(f"[{log_time()}]  INFO| Exclude fields: {args.exclude_fields}")

    # Perform conversion
    try:
        convert_vcf(
            input_path=args.input,
            output_path=args.output,
            include_fields=args.include_fields,
            exclude_fields=args.exclude_fields,
            output_sample=args.output_sample,
        )

    except Exception as error:
        print(f"[{log_time()}]  ERROR| {error}", file=sys.stderr)
        sys.exit(1)

    print(f"[{log_time()}]  INFO| Generated VCF: {args.output}")


if __name__ == "__main__":
    main()

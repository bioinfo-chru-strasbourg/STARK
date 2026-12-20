#!/bin/bash
#################################
##
## STARK Install Tools
##
#################################

SCRIPT_NAME="STARKInstallTools"
SCRIPT_DESCRIPTION="STARK Install Tools"
SCRIPT_RELEASE="1.0.0"
SCRIPT_DATE="19/12/2026"
SCRIPT_AUTHOR="Antony Le Bechec"
SCRIPT_COPYRIGHT="HUS/CPS"
SCRIPT_LICENCE="GNU GPLA V3"

# Realse note
RELEASE_NOTES=$RELEASE_NOTES"# 0.9.0-05/03/2025: Script creation\n";
RELEASE_NOTES=$RELEASE_NOTES"# 1.0.0-19/12/2026: Add pip installation\n";

# Script folder
SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"


# Header
function header () {
	echo "#######################################";
	echo "# $SCRIPT_NAME [$SCRIPT_RELEASE-$SCRIPT_DATE]";
	echo "# $SCRIPT_DESCRIPTION ";
	echo "# $SCRIPT_AUTHOR @ $SCRIPT_COPYRIGHT © $SCRIPT_LICENCE";
	echo "#######################################";
}

# Release
function release () {
	echo "# RELEASE NOTES:";
	echo -e $RELEASE_NOTES
}


# Usage
function usage {
	echo "# USAGE: $(basename $0) [--help] [options...]";
	echo "#";
	echo "### This script manages STARK modules and services.";
	echo "#";
  	echo "# --list_tools=<FILE>          STARK Tools list file";
	echo "#                              List of tools in JSON format";
	echo "#                              Default: 'tools.json'";
  	echo "# --folder_tools=<FOLDER>      STARK tools folder ";
	echo "#                              Default: '/STARK/tools'";
	echo "# --shared_tools=<FOLDER>      STARK shared tools folder ";
	echo "#                              Default: '<folder_tools>/share/current'";
	echo "# --mamba=<PATH>               Mamba binary ";
	echo "#                              Default: 'mamba'";
	echo "# -v|--verbose                 Verbose mode";
	echo "# -d|--debug                   Debug mode";
	echo "# -n|--release                 Script Release";
	echo "# -h|--help                    Help message";
	echo "#";

}




####################################################################################################################################
# Getting parameters from the input
#-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# ":" tells that the option has a required argument, "::" tells that the option has an optional argument, no ":" tells no argument
ARGS=$(getopt -o "vdnh" --long "list_tools:,folder_tools:,shared_tools:,mamba:,verbose,debug,release,help" -- "$@" 2> /dev/null)
if [ $? -ne 0 ]; then
	:
	echo "#[ERROR] Error in the argument list:";
	echo "#[ERROR] $@"
	echo ""
	usage;
	exit;
fi;


PARAM=$@
DEBUG=0
VERBOSE=0

eval set -- "$ARGS"
while true
do
	case "$1" in
		--list_tools)
			TOOLS_JSON=$(echo "$2" | tr "," " ")
			shift 2
			;;
    	--folder_tools)
			TOOLS_DIR="$2"
			shift 2
			;;
  		--shared_tools)
            SHARED_TOOLS="$2"
            shift 2
            ;;
  		--mamba)
			MAMBA="$2"
			shift 2
			;;
        -h|--help)
			usage
			exit 0
			;;
		-v|--verbose)
			VERBOSE=1
			shift 1
			;;
		-d|--debug)
			DEBUG=1
			shift 1
			;;
		--) shift
			break
			;;
		*) 	echo "Option $1 is not recognized. " "Use -h or --help to display the help." && \
			exit 1
			;;
	esac
done

# header
(($NO_HEADER)) || header;



####################################################################################################################################
# Checking the input parameter
#--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

#--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------


(($DEBUG)) && VERBOSE=1

(($DEBUG)) && echo "DEBUG mode"

if [ "$TOOLS_JSON" == "" ]; then
    TOOLS_JSON="tools.json"
fi

if [ "$TOOLS_DIR" == "" ]; then
    TOOLS_DIR="/STARK/tools"
fi

if [ "$SHARED_TOOLS" == "" ]; then
    SHARED_TOOLS="$TOOLS_DIR/shared/current"
fi

if [ "$MAMBA" == "" ]; then
    MAMBA="mamba"
fi

if (($DEBUG)); then
	echo "TOOLS_JSON=$TOOLS_JSON"
	echo "TOOLS_DIR=$TOOLS_DIR"
	echo "SHARED_TOOLS=$SHARED_TOOLS"
	echo "MAMBA=$MAMBA"
fi

# Read the list of tools from the JSON file
TOOLS=$(jq -c '.tools[]' $TOOLS_JSON)


if ((1)); then

    # Shared tools
    TOOLS_LIST_FOR_MAMBA=""
    PATH_TOOLS=""

    # List of tools
    for TOOL in $TOOLS; do 

        # Info
        NAME=$(echo $TOOL | jq -r '.name');
        VERSION=$(echo $TOOL | jq -r '.version');
        TYPE=$(echo $TOOL | jq -r '.type');
        DEST="$TOOLS_DIR/$NAME/$VERSION"

		# Clean version for Mamba
		MAMBA_VERSION=$VERSION

		# Log installation information
        echo "Install $NAME=$VERSION ($TYPE)..."

        # Shared tools
        if [ "$TYPE" == "shared" ]; then
			echo "Shared install"
            TOOLS_LIST_FOR_MAMBA=$TOOLS_LIST_FOR_MAMBA" $NAME=$MAMBA_VERSION"
		# Tools install with mamba
        elif [ "$TYPE" == "mamba" ]; then
			echo "Mamba install"
			if ! $MAMBA create -y -p $TOOLS_DIR/$NAME/$VERSION -c bioconda -c compbiocore -c conda-forge $NAME=$MAMBA_VERSION; then
				echo "#[ERROR] Mamba installation failed."
				exit 1
			fi
            $MAMBA clean -y --all
            find $TOOLS_DIR/$NAME/$VERSION -follow -ignore_readdir_race \( -name '*.a' -o -name '*.pyc' -o -name '*.txt' -o -name '*.md' -o -name '*.pdf' -o  -name '__pycache__' \) -exec rm -rf {} +
		# Tools install with pip
		elif [ "$TYPE" == "pip" ]; then
			echo "Pip install"
			if ! $MAMBA create -y -p $TOOLS_DIR/$NAME/$VERSION python=3.10 pip; then
				echo "#[ERROR] Mamba installation failed."
				exit 1
			fi
			if ! $MAMBA run -p $TOOLS_DIR/$NAME/$VERSION pip install $NAME==$MAMBA_VERSION; then
				echo "#[ERROR] Mamba installation failed - pip install $NAME==$MAMBA_VERSION"
				exit 1
			fi
			$MAMBA clean -y --all
			find $TOOLS_DIR/$NAME/$VERSION -follow -ignore_readdir_race \( -name '*.a' -o -name '*.pyc' -o -name '*.txt' -o -name '*.md' -o -name '*.pdf' -o  -name '__pycache__' \) -exec rm -rf {} +
		# Custom install - tool already installed or manually handled
        elif [ "$TYPE" == "custom" ]; then
            echo "Custom install"
		# No installation commands for custom tools
        else
            echo "WARNING: Unknown type $TYPE"
        fi

        # Linking
        mkdir -p $TOOLS_DIR/$NAME
        echo "Linking $NAME/$VERSION and $NAME/current ($TYPE)"
        echo ln -s $SHARED_TOOLS/ $DEST
        echo ln -s $DEST/ $TOOLS_DIR/$NAME/current

		# Linking for shared tools
        if [ "$TYPE" == "shared" ]; then
            ln -s $SHARED_TOOLS/ $DEST
        fi;
        ln -s $DEST/ $TOOLS_DIR/$NAME/current

		# Update PATH for the current tool
        PATH_TOOLS=$PATH_TOOLS:$TOOLS_DIR/$NAME/$VERSION/bin

    done;

	# Log
	echo "TOOLS_LIST_FOR_MAMBA=$TOOLS_LIST_FOR_MAMBA"

	# Install shared tools with mamba if any are listed
    if [ "$TOOLS_LIST_FOR_MAMBA" != "" ] && ((1)); then
        echo $MAMBA create -y -p $SHARED_TOOLS -c bioconda -c compbiocore -c conda-forge $TOOLS_LIST_FOR_MAMBA
		if ! $MAMBA create -y -p $SHARED_TOOLS -c bioconda -c compbiocore -c conda-forge $TOOLS_LIST_FOR_MAMBA; then
			echo "#[ERROR] Mamba installation failed."
			exit 1
		fi
        $MAMBA clean -y --all
        find $SHARED_TOOLS -follow -ignore_readdir_race \( -name '*.a' -o -name '*.pyc' -o -name '*.txt' -o -name '*.md' -o -name '*.pdf' -o  -name '__pycache__' \) -exec rm -rf {} +
		
    fi;
    
fi;

# Update PATH for tools in ~/.bashrc
if ((1)); then
    echo "PATH_TOOLS=$PATH_TOOLS"
    echo "" >> ~/.bashrc
    echo "# PATH for tools" >> ~/.bashrc
    echo "export PATH=\$PATH$PATH_TOOLS" >> ~/.bashrc
fi;
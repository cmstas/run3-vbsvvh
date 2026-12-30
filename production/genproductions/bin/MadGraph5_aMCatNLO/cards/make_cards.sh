#!/bin/bash
# Make the MadGraph cards of one coupling point, for all signals and both energies.
#
# Usage: make_cards.sh C2W C2Z C3       example: make_cards.sh 1.5 1.5 1.0
#
# The numbers are relative to the Standard Model, so 1 1 1 is the SM point. CV is
# always 1. Change settings here or in run_card_template.dat, never in the cards.
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1

usage() { sed -n '2,/^cd /{/^#/s/^# \{0,1\}//p}' "${BASH_SOURCE[0]}"; exit 1; }
[ $# = 3 ] || usage
for value in "$@"; do
    [[ $value =~ ^-?[0-9]{1,3}(\.[0-9]+)?$ ]] || { echo "ERROR: not a number: $value"; usage; }
done

# 10 and 10.00 -> 10.0; for names 1.5 -> 1p5 and -0.5 -> m0p5
number() { local n; n=$(printf '%g' "$1"); [[ $n == *.* ]] && echo "$n" || echo "$n.0"; }
label() { number "$1" | sed 's/-/m/; s/\./p/'; }
POINT=C2W_$(label "$1")_C2Z_$(label "$2")_C3_$(label "$3")

for ENERGY in 13 13.6; do
    case $ENERGY in
        13)   FOLDER=run2_13TeV;   EBEAM=6500.0; TEV=13TeV ;;
        13.6) FOLDER=run3_13p6TeV; EBEAM=6800.0; TEV=13p6TeV ;;
    esac
    for SIGNAL in VBSWWH_OS VBSWWH_SS VBSWZH VBSZZH; do
        case $SIGNAL in
            VBSWWH_OS) PROCESS="generate p p > w+ w- h j j QCD=0" ;;
            VBSWWH_SS) PROCESS="generate p p > w+ w+ h j j QCD=0
add process p p > w- w- h j j QCD=0" ;;
            VBSWZH)    PROCESS="define w = w+ w-
generate p p > w z h j j QCD=0" ;;
            VBSZZH)    PROCESS="generate p p > z z h j j QCD=0" ;;
        esac
        NAME=${SIGNAL}_${POINT}_${TEV}_4f_LO
        OUT=$FOLDER/$POINT/$NAME
        mkdir -p "$OUT"
        cat > "$OUT/${NAME}_proc_card.dat" <<C
import model HHVBF_UFO_C2W_C2Z-4FSZeroYukawa

$PROCESS

output $NAME -nojpeg
C
        # Couplings of this model: 1 is CV, 2 is C2W, 3 is C2Z, 4 is C3
        cat > "$OUT/${NAME}_customizecards.dat" <<C
set param_card NEW 1 1.0
set param_card NEW 2 $(number "$1")
set param_card NEW 3 $(number "$2")
set param_card NEW 4 $(number "$3")
C
        echo HHVBF_UFO_C2W_C2Z.zip > "$OUT/${NAME}_extramodels.dat"
        sed "s/@EBEAM@/$EBEAM/" run_card_template.dat > "$OUT/${NAME}_run_card.dat"
        echo "$OUT"
    done
done

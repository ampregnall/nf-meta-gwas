#!/usr/bin/env bash
# Check which file each samplesheet row sends to MUNGE_SUMSTATS, and that invalid
# samplesheets stop the run before any task starts.
set -uo pipefail

repo=$(cd "$(dirname "$0")/../.." && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cd "$work"
failed=0

# Each file contains its own path, so the tests can tell which one was used.
# "wrong" would be used if relative paths started from the samplesheet's folder.
mkdir -p raw/T1 raw/T2 given "given/a folder" sheets/given
for f in raw/T1/C1-T1-eur.sumstats.txt.gz raw/T1/C2-T1-eur.sumstats.txt.gz \
         raw/T1/C1-T1-afr.sumstats.txt.gz raw/T2/C1-T2-eur.sumstats.txt.gz \
         given/abs.tsv.gz given/rel.txt given/wide.tsv given/plain.txt.gz \
         given/comma.csv given/block.txt.bgz given/at@name.txt given/x.vcf.gz.txt \
         "given/a folder/file.txt" given/T1-C1-eur.sumstats.munged.txt.gz \
         given/T1-C1-eur.filter_stats.txt; do
    echo "$f" > "$f"
done
echo wrong > sheets/given/rel.txt
ln -s rel.txt given/link.txt
mkdir -p linked/T1
ln -s "$work/given/rel.txt" linked/T1/C1-T1-eur.sumstats.txt.gz
ln -s "$work/given/rel.txt" linked/T1/C2-T1-eur.sumstats.txt.gz

run() {
    rm -rf work
    nextflow run "$repo/main.nf" -stub -profile test -params-file "$repo/tests/stub/core.json" \
        -ansi-log false --raw_dir "$work/raw" --input sheets/in.csv "$@" > out.log 2>&1
}

fail() { echo "FAILED: $1"; cat out.log; failed=1; }

# Print "<phenotype>-<cohort>-<population> <path written in the input file>" for
# each MUNGE_SUMSTATS task. Its munged file is a real file; other tasks link to it.
staged() {
    find work -type f -name '*.sumstats.munged.txt.gz' | while read -r out; do
        id=$(basename "$out" .sumstats.munged.txt.gz)
        find "$(dirname "$out")" -type l | while read -r input; do
            source=$(cat "$input")
            if [ "$(basename "$input")" = "$(basename "$source")" ]; then
                echo "$id $source"
            else
                echo "$id $source was renamed to $(basename "$input")"
            fi
        done
    done | LC_ALL=C sort
}

# accepts <name> <expected output of staged> <samplesheet lines>
accepts() {
    local name=$1 want=$2; shift 2
    printf '%s\n' "$@" > sheets/in.csv
    run || { fail "$name: the run failed"; return; }
    if [ "$(staged)" = "$want" ]; then
        echo "OK:     $name"
    else
        fail "$name"; diff <(echo "$want") <(staged)
    fi
}

# rejects <name> <expected text> <nextflow options, or ""> <samplesheet lines>
rejects() {
    local name=$1 text=$2 options=$3; shift 3
    printf '%s\n' "$@" > sheets/in.csv
    # $options is unquoted so that each option is a separate word
    if run $options; then
        fail "$name: the run succeeded"
    elif ! grep -qF -- "$text" out.log; then
        fail "$name: expected the message: $text"
    elif [ -n "$(find work -name .command.run 2>/dev/null)" ]; then
        fail "$name: tasks started before the error"
    else
        echo "OK:     $name"
    fi
}

old='phenotype,trait_type,population,cohort,col_overrides'
new="$old,sumstats"
cols1='"chrom=c,pos=p,ea=a1,nea=a2,beta=b1,se=s1,eaf=f"'
cols2='"chrom=c,pos=p,ea=a1,nea=a2,beta=b2,se=s2,eaf=f"'

# ---- Valid samplesheets

accepts 'no sumstats column' \
'T1-C1-afr raw/T1/C1-T1-afr.sumstats.txt.gz
T1-C1-eur raw/T1/C1-T1-eur.sumstats.txt.gz
T1-C2-eur raw/T1/C2-T1-eur.sumstats.txt.gz' \
    "$old" T1,binary,eur,C1, T1,binary,eur,C2, T1,binary,afr,C1,

accepts 'absolute path' 'T1-C1-eur given/abs.tsv.gz' \
    "$new" "T1,binary,eur,C1,,$work/given/abs.tsv.gz"

accepts 'relative path starts from the launch directory' 'T1-C1-eur given/rel.txt' \
    "$new" T1,binary,eur,C1,,given/rel.txt

accepts 'rows with and without paths' \
'T1-C1-afr raw/T1/C1-T1-afr.sumstats.txt.gz
T1-C1-eur given/abs.tsv.gz
T1-C2-eur given/rel.txt
T2-C1-eur raw/T2/C1-T2-eur.sumstats.txt.gz' \
    "$new" "T1,binary,eur,C1,,$work/given/abs.tsv.gz" T1,binary,eur,C2,,given/rel.txt \
    T1,binary,afr,C1,, T2,continuous,eur,C1

# Also fails if trait_type and col_overrides are mixed up: the rows would then
# look like they read the same results.
accepts 'different column order, and one file with two sets of columns' \
'T1-C1-afr raw/T1/C1-T1-afr.sumstats.txt.gz
T1-C1-eur given/wide.tsv
T1-C2-eur given/wide.tsv' \
    sumstats,cohort,col_overrides,population,phenotype,trait_type \
    "given/wide.tsv,C1,$cols1,eur,T1,binary" "given/wide.tsv,C2,$cols2,eur,T1,binary" \
    ,C1,,afr,T1,binary
grep -qF 'same sumstats file' out.log && fail 'one file with two sets of columns: unexpected warning'

accepts 'one file for two phenotypes' \
'T1-C1-eur given/plain.txt.gz
T2-C1-eur given/plain.txt.gz' \
    "$new" T1,binary,eur,C1,,given/plain.txt.gz T2,binary,eur,C1,,given/plain.txt.gz
grep -qF 'used for more than one phenotype' out.log || fail 'one file for two phenotypes: no warning'

# This ran before the sumstats column was added, so it must still run
printf '%s\n' "$old" T1,binary,eur,C1, T1,binary,eur,C2, > sheets/in.csv
if run --raw_dir "$work/linked"; then
    echo 'OK:     symlinks to one file in raw_dir'
else
    fail 'symlinks to one file in raw_dir'
fi

# ---- Invalid samplesheets

row=T1,binary,eur,C1,

rejects 'missing file in raw_dir' 'C9-T1-eur.sumstats.txt.gz (samplesheet entry 2)' '' \
    "$old" "$row" T1,binary,eur,C9,
for options in '' '--validate_params false'; do
    rejects "missing file in sumstats $options" \
        "Entry 2: Error for field 'sumstats' (given/none.txt): the file or directory 'given/none.txt' does not exist" \
        "$options" "$new" "$row," T1,binary,eur,C2,,given/none.txt
    rejects "duplicate row $options" \
        'Entry 3: Detected duplicate entries: [phenotype:T1, cohort:C1, population:eur]' \
        "$options" "$new" "$row,given/rel.txt" T1,binary,eur,C2,, "$row,given/abs.tsv.gz"
done

rejects 'CSV file'         'must be a tab-separated' '' "$new" "$row,given/comma.csv"
rejects 'BGZ extension'    'must be a tab-separated' '' "$new" "$row,given/block.txt.bgz"
rejects 'space in a path'  "can't contain spaces"    '' "$new" "$row,given/a folder/file.txt"
rejects 'wildcard'         "can't contain spaces"    '' "$new" "$row,given/r?l.txt"
rejects '@ in a file name' "can't contain spaces"    '' "$new" "$row,given/at@name.txt"
rejects 'vcf.gz in a file name' 'Rename the file'    '' "$new" "$row,given/x.vcf.gz.txt"
for f in T1-C1-eur.sumstats.munged.txt.gz T1-C1-eur.filter_stats.txt; do
    rejects "same name as an output: $f" 'Rename the file' '' "$new" "$row,given/$f"
    [ "$(cat "given/$f")" = "given/$f" ] || fail "$f was overwritten"
done

rejects 'one file twice for a phenotype' 'T1/C1/eur, T1/C1/afr' '' \
    "$new" "$row,given/rel.txt" "T1,binary,afr,C1,,$work/given/../given/rel.txt"
rejects 'one file twice for a phenotype, through a symlink' 'T1/C1/eur, T1/C2/eur' '' \
    "$new" "$row,given/rel.txt" T1,binary,eur,C2,,given/link.txt
rejects 'file in sumstats and raw_dir for a phenotype' 'T1/C1/eur, T1/C9/eur' '' \
    "$new" "$row," T1,binary,eur,C9,,raw/T1/C1-T1-eur.sumstats.txt.gz

exit $failed

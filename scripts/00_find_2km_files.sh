#!/bin/bash
# RUN THIS FIRST, on Expanse. Finds the files behind the 2 km run and lists how old they are.
# Expanse deletes scratch files 90 days after creation, and project space 90 days after an allocation ends.
# Usage: bash scripts/00_find_2km_files.sh [folder ...]      It only reads and lists.
dirs=("$@"); [ $# -eq 0 ] && dirs=("$HOME" /expanse/lustre/projects/*/"$USER" "/expanse/lustre/scratch/$USER" /expanse/lustre/projects/cla342/pdamien/eastcoast /home/pdamien/ucla-roms/Work)   # the last two: where the 2 km inputs and source came from (notes of July 8, 2025)
out=found_2km_files.txt; : > "$out"
for d in "${dirs[@]}"; do [ -d "$d" ] || continue; echo "searching $d"
 find "$d" \( -iname "eastcoast*ini*" -o -iname "eastcoast*bry*" -o -iname "eastcoast*rst*" -o -iname "eastcoast*.in" -o -iname "eastcoast*frc*" -o -iname "eastcoast_avg*" -o -iname "*ext*2018*.nc" -o -iname "*tide*.nc" -o -iname "*bulk*2018*" -o -iname "*era5*2018*" -o -iname "extract_data.opt" -o -iname "cppdefs.opt" \) -type f -printf "%TY-%Tm-%Td %12s %p\n" 2>/dev/null >> "$out"
done
grep -v "Examples/\|\.[0-9][0-9]*\.nc$" "$out" | sort | tail -80
echo; echo "$(wc -l < "$out") files listed in $out (split pieces such as name.000.nc are only in that file)"
echo "The 2 km run started from eastcoast_ini20180422. Matches:"; grep -c "ini20180422" "$out"
echo "To protect a folder, copy it off scratch:  rsync -av FOLDER /expanse/lustre/projects/PROJECT/$USER/keep/"

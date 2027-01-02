# Shared helpers. Sourced by the numbered scripts.
last_day(){ date -d "$START +$(python -c "import math;print(math.ceil($DAYS)+1)") days" +%F; }        # forcing ends one day after the run
first_day(){ [ "$1" = nc600 ] && echo "$START" || date -d "$START +$(python -c "import math;print(max(0,math.floor(${SPINUP_DAYS:-1})-1))") days" +%F; }   # the 200 m wind file begins a day before the 200 m run
bulk_file(){ echo "$WORK/forcing/$1_bulk_$(first_day $1)_$(last_day).nc"; }                                    # dates in the name: changed dates never reuse an old file
# join_out DIR 'PATTERN': joins split output, each file only once. Skips floats (*_part.*, see tools/join_floats.py) and edge data (*_ext.*, see tools/prep/join_boundary.py). A join that was cut short is never taken for a good one.
join_out()( local d=$1 b t; cd "$d"; for b in $(ls $2 2>/dev/null | sed -nE 's/(\.[0-9]{14})\.[0-9]+\.nc$/\1/p' | grep -vE '_(part|ext)\.' | sort -u); do [ -f "$b.nc" ] && continue
  t=$(mktemp -d ./join.XXXXXX); (cd "$t" && ln -s ../"$b".[0-9]*.nc . && ncjoin "$b".[0-9]*.nc > join.log 2>&1) && [ -s "$t/$b.nc" ] && python -c "import sys;from netCDF4 import Dataset;Dataset(sys.argv[1])" "$t/$b.nc" || { echo "could not join $d/$b: see $d/$t/join.log"; return 1; }
  mv "$t/$b.nc" . && rm -r "$t"; done; )      # in a subshell: the folder of the caller stays
# build_nest NAME PARENT_GRID CHILD_GRID PARENT_3D_FILES EDGE_FILES SET_NAME BULK TIDE EDATA N TILES DT NDTFAST FEATURES
build_nest(){ set -e
 local name=$1 pg=$2 cg=$3 files=$4 ext=$5 set_=$6 bulk=$7 tide=$8 edata=$9 N=${10} tiles=${11} dt=${12} nf=${13} on=${14} P="$HATTERAS_REPO/tools" C="$WORK/runs/$1" first
 for f in "$cg" "$bulk"; do [ -s "$f" ] || { echo "missing $f"; exit 1; }; done
 [ -n "$tide" ] && [ -z "$ext" ] && echo "WARNING: tidal potential is on, but the edges come from daily fields and carry no tide. Fine for a test, not for results."
 mkdir -p "$WORK/runs"; cd "$WORK/runs"; on=bulk,$on; [ -n "$tide" ] && on=$on,tidepot; { [ -n "$edata" ] || [ "${SECTIONS:-}" = yes ]; } && on=$on,extract
 first=$(python -c "import datetime as d;print((d.date.fromisoformat('$START')-d.date(2000,1,1)).days)"); [ -n "${START_DAY:-}" ] && first=$START_DAY
 local riv="" nriv=0 r0 r1 gl=()      # rivers whose mouth is inside this grid. The others come in through the edges, from the parent run
 if [ "${RIVERS:-}" = yes ]; then riv="$WORK/forcing/rivers_$name.nc"; mkdir -p "$WORK/forcing"      # 20 days more than the run, for continuations
  read -r r0 r1 < <(python -c "import datetime as d,math;f=lambda x:(d.date(2000,1,1)+d.timedelta(int(x))).isoformat();print(f($first),f(math.ceil($first+$DAYS)+20))")
  if ls "$WORK"/glorys/glorys_2018*.nc > /dev/null 2>&1; then gl=(--glorys "$WORK/glorys/glorys_2018*.nc"); fi
  python "$P/prep/add_rivers.py" "$cg" --nest "$riv" --tiles "$tiles" "$r0" "$r1" "${gl[@]}" ${RIVER_ARGS:-} > "$riv.txt" || { cat "$riv.txt"; exit 1; }
  cat "$riv.txt"; nriv=$(sed -n 's/^NRIV //p' "$riv.txt"); if [ "${nriv:-0}" -gt 0 ]; then on=$on,rivers; else riv=""; fi; fi
 python "$P/make_case.py" "$name" --grid "$cg" --N "$N" --tiles "$tiles" --dt "$dt" --ndtfast "$nf" --days "$DAYS" --on "$on" --cluster "${CLUSTER_CASE:-$CLUSTER}" --account "$ACCOUNT" --ntides 10 ${riv:+--nriv $nriv} ${EXTRA_CASE:-} --build
 rm -f "$C/input/grd.nc"; cp "$cg" "$C/input/grd.nc"; cp "$bulk" "$C/input/frc.nc"; [ -n "$tide" ] && cp "$tide" "$C/input/tide.nc"; [ -n "$edata" ] && cp "$edata" "$C/input/edata.nc"; [ -n "$riv" ] && cp "$riv" "$C/input/river.nc"
 local K="${KEEP:-}"; [ -z "$K" ] || mkdir -p "$K"      # KEEP=folder: the finished start and edge files wait there, so a job that ran out of time need not make them again
 if [ -n "$K" ] && [ -s "$K/ini.nc" ]; then cp "$K/ini.nc" "$C/input/ini.nc"; echo "start file kept from the try before"; else
 python "$P/prep/parent3d_to_nest.py" "$pg" "$cg" "$N" 5 2 300 "$C/input/x" $files --start "$first" ${ext:+--ini-only}
 mv "$C/input/x_ini.nc" "$C/input/ini.nc"
 [ -z "${INI_HOOK:-}" ] || python "$INI_HOOK" "$cg" "$C/input/ini.nc"      # changes to the start file, as for the sounds
 [ -z "$K" ] || { cp "$C/input/ini.nc" "$K/ini.part"; mv "$K/ini.part" "$K/ini.nc"; }; fi; echo "start file done, $(date +%T)"
 if [ -n "$ext" ]; then W=25; if [ -n "$K" ] && [ -s "$K/bry.nc" ]; then cp "$K/bry.nc" "$C/input/bry.nc"; echo "edge file kept from the try before"; else
  python "$P/prep/join_boundary.py" "$set_" "$C/input/bry_p.nc" $ext --days "$first" "$(python -c "print($first+$DAYS)")"; python "$P/prep/edge_levels.py" "$cg" "$C/input/bry_p.nc" "$C/input/bry.nc" "$N" 5 2 300; rm -f "$C/input/bry_p.nc"
  [ -z "$K" ] || { cp "$C/input/bry.nc" "$K/bry.part"; mv "$K/bry.part" "$K/bry.nc"; }; fi; echo "edge file done, $(date +%T)"
 else mv "$C/input/x_bry.nc" "$C/input/bry.nc"; W=0; fi
 python "$P/prep/conserve_volume.py" "$cg" "$C/input/bry.nc" --window $W
 case ",$on," in *,dye,*) python "$P/prep/add_dyes.py" --ini "$C/input/ini.nc" --bry "$C/input/bry.nc" --frc "$C/input/frc.nc" ${riv:+--river "$C/input/river.nc"} ${DYE_DEPTH:+--grid "$cg" --depth "$DYE_DEPTH"};; esac
 [ "${SECTIONS:-}" = yes ] && { [ -n "$edata" ] || rm -f "$C/input/edata.nc"; python "$P/make_sections.py" "$C"; }     # full-depth sections every 30 minutes
 python "$P/check_case.py" "$C" --partition && echo "Submit with:  cd $C && sbatch run.sl"; }

#!/usr/bin/env bash
# Run `python show_matching.py <file.npz>` for the .npz files under results/.
# Each viewer window blocks: close it to get the next one. Ctrl-C stops.
#
#   ./show_results.sh                      # folders listed in FOLDERS below
#   ./show_results.sh topkids scape        # these folders instead
#   ./show_results.sh -l [folders...]      # only list the files, don't open them
#   ./show_results.sh -r [folders...]      # render a .png next to each .npz, no window

cd "$(dirname "$0")" || exit 1
RESULTS=results
PY=python

# ---- edit freely: folders under results/ (comment out to skip) ----
FOLDERS=(
  topkids
  scape
  scapet
  human10
# horse
# old
)
FILTER=""        # only files whose name contains this, e.g. "dec3000" or "kid17"

# orientation per folder: data axes shown as screen right, up, toward viewer
axes_for() {
  case "$1" in
    scape)   echo "-z,x,-y" ;;
    scapet)  echo "-z,y,x" ;;
    topkids) echo "x,z,-y" ;;
    human10) echo "-x,y,-z" ;;
    *)       echo "x,y,z" ;;
  esac
}

list_only=0
extra=""
case "$1" in
  -l) list_only=1; shift ;;
  -r) extra="--screenshot"; shift ;;
esac
[ $# -gt 0 ] && FOLDERS=("$@")
trap 'echo; exit 130' INT

for folder in "${FOLDERS[@]}"; do
  dir="$RESULTS/$folder"
  if [ ! -d "$dir" ]; then echo "!! no such folder: $dir"; continue; fi
  echo "=== $folder"
  # fd 3 keeps the file list separate from the viewer's stdin
  while IFS= read -r f <&3; do
    echo "  $f"
    [ "$list_only" -eq 1 ] && continue
    $PY show_matching.py "$f" --axes="$(axes_for "$folder")" $extra || echo "  !! failed: $f"
  done 3< <(find "$dir" -type f -name "*${FILTER}*.npz" | sort)
done

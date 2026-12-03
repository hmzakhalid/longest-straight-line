#!/usr/bin/env bash
# Package the paper source for arXiv: paper/arxiv.tar.gz (main.tex, its inputs, the figures).
# Stops if a placeholder like "[affiliation]" or "[repository URL]" is still in the source.
set -euo pipefail
cd "$(dirname "$0")/../paper"
if grep -n -E '\[(affiliation|repository URL|link|TODO|TBD)\]' ./*.tex; then
  echo "placeholder left in the source (above); not packaging" >&2; exit 1
fi
files=(main.tex $(grep -o '\\input{[^}]*}' main.tex | sed 's/\\input{\(.*\)}/\1.tex/') \
       $(grep -ho '\\includegraphics\(\[[^]]*\]\)\?{[^}]*}' ./*.tex | sed 's/.*{\(.*\)}/\1/'))
for f in "${files[@]}"; do [ -f "$f" ] || { echo "missing: $f" >&2; exit 1; }; done
COPYFILE_DISABLE=1 tar --no-xattrs --no-mac-metadata --uid 0 --gid 0 --uname "" --gname "" -czf arxiv.tar.gz "${files[@]}"
echo "paper/arxiv.tar.gz: ${#files[@]} files"; tar -tzf arxiv.tar.gz | tr '\n' ' '; echo

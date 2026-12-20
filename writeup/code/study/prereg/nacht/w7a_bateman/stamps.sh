cd /home/bas/tien-experimenten/nacht/w7a_bateman
for f in LAWS_*.md test1/*.txt test2/*.txt test2/*.json test3/*.txt predictions_1.json x4_tables.json; do [ -e "$f" ] && echo "$(stat -c %y "$f" | cut -c1-23) $f"; done | sort
for s in LAWS_*.sha256; do sha256sum -c "$s"; done

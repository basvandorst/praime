#!/bin/bash
# usage: shot.sh name experiment start size zerosSlider labels(true/false) [extra js]
s=/tmp/claude-1000/-home-bas-praime/67f6a8f5-127c-4edb-b7cd-db53b12e74ae/scratchpad
B=~/.cache/ms-playwright/chromium_headless_shell-1228/chrome-headless-shell-linux64/chrome-headless-shell
python3 -I - "$@" <<'PY'
import sys
name,exp,start,size,zs,labels=sys.argv[1:7]; extra=sys.argv[7] if len(sys.argv)>7 else ""
s="/tmp/claude-1000/-home-bas-praime/67f6a8f5-127c-4edb-b7cd-db53b12e74ae/scratchpad/"
t=open("$LIVE_SITE/public/prime.html",encoding="utf-8").read()
a='applyDefaults();\nrender();'
assert a in t
t=t.replace(a,f'applyDefaults();$("experiment").value="{exp}";$("start").value={start};$("limit").value={size};$("limitNum").value={size};$("zeros").value="{zs}";$("zerosLabel").textContent=zeroCount();$("showLabels").checked={labels};{extra}\nrender();',1)
t=t.replace('window.addEventListener("pageshow"','window.addEventListener("never"')
t=t.replace('</style>','.filters,.results-top,.table-panel,.legend-panel,.selected-panel,.zoom-ctrl,.zoom-hint{display:none!important}.layout{grid-template-columns:minmax(0,1fr)!important}main{padding:0!important;max-width:none!important}svg{max-height:none!important}</style>',1)
open(s+name+".html","w",encoding="utf-8").write(t)
PY
timeout 90 $B --no-sandbox --disable-gpu --hide-scrollbars --window-size=${SHOTSIZE:-1000},${SHOTSIZE:-1000} --virtual-time-budget=8000 --screenshot=$s/$1.png "file://$s/$1.html" 2>&1 | grep -i "Uncaught" | head -2

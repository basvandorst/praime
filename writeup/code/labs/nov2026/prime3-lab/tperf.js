const { spawn } = require('child_process'); const fs = require('fs'), path = require('path');
const file = path.resolve(process.argv[2]); const runs = JSON.parse(process.argv[3]);
const B = fs.readdirSync(process.env.HOME + '/.cache/ms-playwright').filter(d => d.startsWith('chromium_headless_shell')).map(d => `${process.env.HOME}/.cache/ms-playwright/${d}/chrome-headless-shell-linux64/chrome-headless-shell`).pop();
const port = 9400 + Math.floor(Math.random() * 400);
const ch = spawn(B, ['--no-sandbox', '--disable-gpu', '--hide-scrollbars', `--remote-debugging-port=${port}`, '--window-size=1100,1400', 'about:blank'], { stdio: 'ignore' });
const sleep = ms => new Promise(r => setTimeout(r, ms));
(async () => {
  let L; for (let i = 0; i < 50; i++) { try { L = await (await fetch(`http://127.0.0.1:${port}/json/list`)).json(); break; } catch (e) { await sleep(200); } }
  const ws = new WebSocket(L.find(t => t.type === 'page').webSocketDebuggerUrl); let id = 0; const pend = new Map(); const errs = [];
  ws.onmessage = m => { const d = JSON.parse(m.data); if (d.id && pend.has(d.id)) { pend.get(d.id)(d); pend.delete(d.id); } if (d.method === 'Runtime.exceptionThrown') errs.push(JSON.stringify(d.params.exceptionDetails).slice(0, 300)); };
  await new Promise(r => ws.onopen = r);
  const send = (method, params = {}) => new Promise(r => { const i = ++id; pend.set(i, r); ws.send(JSON.stringify({ id: i, method, params })); });
  const ev = async (e, to) => { const p = send('Runtime.evaluate', { expression: e, returnByValue: true, awaitPromise: true }); const r = await Promise.race([p, sleep(to || 60000).then(() => null)]); return r === null ? 'TIMEOUT' : r.result?.result?.value; };
  await send('Page.enable'); await send('Runtime.enable');
  for (const r of runs) {
    errs.length = 0; const t0 = Date.now();
    await send('Page.navigate', { url: 'file://' + file + '?' + r.q });
    let ready = 'TIMEOUT'; for (let i = 0; i < 90; i++) { await sleep(200); const v = await ev('typeof S!=="undefined"&&S.L&&document.getElementById("status").innerText.length>0', 1000); if (v === true) { ready = Date.now() - t0; break; } }
    const out = ready === 'TIMEOUT' ? 'skip' : await ev(`(()=>{const R={};let a=performance.now();draw();R.draw=Math.round(performance.now()-a);a=performance.now();for(let i=0;i<5;i++){S.tau=Math.floor(S.tau)+1;draw();}R.step=Math.round((performance.now()-a)/5);R.H=Math.round(S.L.H);R.n=S.L.n;R.N=S.N;R.st=document.getElementById("status").innerText.slice(0,${r.len||110});R.end=document.getElementById("status").innerText.slice(-150);R.rec=document.getElementById("record").innerText.replace(/\\s+/g," ").slice(0,${r.rl||0});return JSON.stringify(R);})()`, 90000);
    console.log(r.q, '| ready ms', ready, '|', out, '| errors', errs.length, errs[0] || '');
    if (out === 'TIMEOUT' || ready === 'TIMEOUT') { await send('Page.navigate', { url: 'about:blank' }); await sleep(500); }
  }
  ws.close(); ch.kill();
})().catch(e => { console.error(e); ch.kill(); process.exit(1); });

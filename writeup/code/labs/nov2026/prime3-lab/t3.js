const { spawn } = require('child_process'); const fs = require('fs'), path = require('path');
const file = path.resolve(process.argv[2]); const runs = JSON.parse(process.argv[3]);
const B = fs.readdirSync(process.env.HOME + '/.cache/ms-playwright').filter(d => d.startsWith('chromium_headless_shell')).map(d => `${process.env.HOME}/.cache/ms-playwright/${d}/chrome-headless-shell-linux64/chrome-headless-shell`).pop();
const port = 9400 + Math.floor(Math.random() * 400);
const ch = spawn(B, ['--no-sandbox', '--disable-gpu', '--hide-scrollbars', `--remote-debugging-port=${port}`, '--window-size=' + (process.env.WW || 1100) + ',' + (process.env.WH || 1400), 'about:blank'], { stdio: 'ignore' });
const sleep = ms => new Promise(r => setTimeout(r, ms));
(async () => {
  let L; for (let i = 0; i < 50; i++) { try { L = await (await fetch(`http://127.0.0.1:${port}/json/list`)).json(); break; } catch (e) { await sleep(200); } }
  const ws = new WebSocket(L.find(t => t.type === 'page').webSocketDebuggerUrl); let id = 0; const pend = new Map(); const errs = [];
  ws.onmessage = m => { const d = JSON.parse(m.data); if (d.id && pend.has(d.id)) { pend.get(d.id)(d); pend.delete(d.id); } if (d.method === 'Runtime.exceptionThrown') errs.push(JSON.stringify(d.params.exceptionDetails).slice(0, 400)); };
  await new Promise(r => ws.onopen = r);
  const send = (method, params = {}) => new Promise(r => { const i = ++id; pend.set(i, r); ws.send(JSON.stringify({ id: i, method, params })); });
  const ev = async e => { const r = await send('Runtime.evaluate', { expression: e, returnByValue: true, awaitPromise: true }); return r.result?.result?.value; };
  await send('Page.enable'); await send('Runtime.enable');
  for (const r of runs) {
    errs.length = 0;
    await send('Page.navigate', { url: 'file://' + file + '?' + r.q }); await sleep(700);
    if (r.js) { await ev(r.js); await sleep(r.wait || 300); }
    const info = await ev('JSON.stringify({cmp:document.getElementById("compare")?document.getElementById("compare").innerText:"",st:$("status").innerText,rec:$("record").innerText,pr:$("primes").innerText.slice(0,90),H:S.L.H,W:S.W,sw:document.documentElement.scrollWidth+"/"+document.documentElement.clientWidth,tau:S.tau})');
    if (r.out) console.log('  out:', await ev(r.out));
    const clip = JSON.parse(await ev('(()=>{const b=document.getElementById("stage").getBoundingClientRect();return JSON.stringify({x:b.x,y:b.y+window.scrollY,width:b.width,height:b.height,scale:1});})()'));
    const s = await send('Page.captureScreenshot', { format: 'jpeg', quality: 72, captureBeyondViewport: true, clip });
    fs.writeFileSync(`shots/${r.tag}.jpg`, Buffer.from(s.result.data, 'base64'));
    console.log(r.tag, JSON.parse(info).st.slice(0,200), '||', JSON.parse(info).rec.replace(/\s+/g,' ').slice(0,330), '|| sw', JSON.parse(info).sw, 'errors', errs.length, errs[0] || '');
  }
  ws.close(); ch.kill();
})().catch(e => { console.error(e); ch.kill(); process.exit(1); });

const { spawn } = require('child_process'); const fs = require('fs');
const B = process.argv[2], port = 9300 + Math.floor(Math.random() * 90);
const ch = spawn(B, ['--no-sandbox', '--disable-gpu', '--hide-scrollbars', `--remote-debugging-port=${port}`, '--window-size=900,1500', 'about:blank'], { stdio: 'ignore' });
const sleep = ms => new Promise(r => setTimeout(r, ms));
(async () => {
  let L; for (let i = 0; i < 50; i++) { try { L = await (await fetch(`http://127.0.0.1:${port}/json/list`)).json(); break; } catch (e) { await sleep(200); } }
  const ws = new WebSocket(L.find(t => t.type === 'page').webSocketDebuggerUrl); let id = 0; const pend = new Map();
  ws.onmessage = m => { const d = JSON.parse(m.data); if (d.id && pend.has(d.id)) { pend.get(d.id)(d); pend.delete(d.id); } };
  await new Promise(r => ws.onopen = r);
  const send = (method, params = {}) => new Promise(r => { const i = ++id; pend.set(i, r); ws.send(JSON.stringify({ id: i, method, params })); });
  await send('Page.enable'); await send('Runtime.enable');
  await send('Page.navigate', { url: 'file://$LIVE_SITE/public/prime2-patterns.html' }); await sleep(2500);
  for (const [sel, name] of [['#ten', 'rep_ten'], ['#ten-found', 'rep_found'], ['#new-scales', 'rep_scales']]) {
    await send('Runtime.evaluate', { expression: `document.querySelectorAll("img").forEach(i=>i.loading="eager");document.querySelector("${sel}").scrollIntoView()` }); await sleep(1500);
    const r = await send('Runtime.evaluate', { expression: `(()=>{const b=document.querySelector("${sel}").getBoundingClientRect();return JSON.stringify({x:b.x,y:b.y+window.scrollY,width:b.width,height:Math.min(b.height,1900),scale:1});})()`, returnByValue: true });
    const s = await send('Page.captureScreenshot', { format: 'jpeg', quality: 70, captureBeyondViewport: true, clip: JSON.parse(r.result.result.value) });
    fs.writeFileSync(`shots/${name}.jpg`, Buffer.from(s.result.data, 'base64'));
  }
  ws.close(); ch.kill();
})().catch(e => { console.error(e); ch.kill(); process.exit(1); });

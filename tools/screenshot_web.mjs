// Web UI screenshot for the README: start 'um web --port 8765 --no-browser', open the demo project, then
//   node tools/screenshot_web.mjs docs/images/web-plot-studio.png
// Uses headless Google Chrome over the DevTools protocol (Node 22+ for the built-in WebSocket).
import {spawn} from 'node:child_process'; import fs from 'node:fs';
const out=process.argv[2], theme=process.argv[3]||'light';
const ch=spawn('/Applications/Google Chrome.app/Contents/MacOS/Google Chrome',['--headless=new','--remote-debugging-port=9333','--user-data-dir='+fs.mkdtempSync('/tmp/umshot-'),'--window-size=1400,900','--hide-scrollbars','about:blank'],{stdio:'ignore'});
const sleep=t=>new Promise(r=>setTimeout(r,t));
await sleep(2500);
const tabs=await (await fetch('http://127.0.0.1:9333/json')).json();
const ws=new WebSocket(tabs.find(t=>t.type==='page').webSocketDebuggerUrl); await new Promise(r=>ws.onopen=r);
let id=0; const pend={}; ws.onmessage=e=>{const m=JSON.parse(e.data); if(pend[m.id]){pend[m.id](m.result);delete pend[m.id]}};
const send=(method,params={})=>new Promise(r=>{const i=++id;pend[i]=r;ws.send(JSON.stringify({id:i,method,params}))});
await send('Emulation.setDeviceMetricsOverride',{width:1400,height:900,deviceScaleFactor:2,mobile:false});
await send('Emulation.setEmulatedMedia',{features:[{name:'prefers-color-scheme',value:theme}]});
await send('Page.navigate',{url:'http://127.0.0.1:8765/'}); await sleep(4000);
await send('Runtime.evaluate',{expression:"go('plots')"}); await sleep(10000);
const s=await send('Page.captureScreenshot',{format:'png'}); fs.writeFileSync(out,Buffer.from(s.data,'base64'));
ws.close(); ch.kill();

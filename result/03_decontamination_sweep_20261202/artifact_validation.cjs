
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm');
const html=fs.readFileSync(process.argv[2],'utf8');
const payload=JSON.parse(html.match(/<script id="payload" type="application\/json">([\s\S]*?)<\/script>/)[1]);
const code=html.match(/<script>([\s\S]*?)<\/script>/)[1];
const cards={};let callback=null;
for(const id of Object.keys(payload.studies)){
 const selectors={};
 for(const key of ['.threshold','.view','.play','.frame','.value','.metrics']) selectors[key]={value:key==='.view'?'raw':'0',events:{},addEventListener(e,f){this.events[e]=f;}};
 cards[id]={querySelector(s){return selectors[s];},selectors};
}
const document={hidden:false,getElementById(id){return id==='payload'?{textContent:JSON.stringify(payload)}:cards[id];},addEventListener(){}};
vm.runInNewContext(code,{document,setInterval(f){callback=f;return 1;},clearInterval(){callback=null;}});
for(const [id,card] of Object.entries(cards)){
 const e=card.selectors,info=payload.studies[id];
 assert.equal(e['.value'].textContent,'0.1');
 e['.threshold'].value='3';e['.threshold'].events.input();assert.equal(e['.value'].textContent,'0.4');
 assert.equal(e['.frame'].src,info.frames.raw[3]);
 e['.view'].value='relative';e['.view'].events.change();assert.equal(e['.frame'].src,info.frames.relative[3]);
 e['.play'].events.click();assert.equal(e['.play'].textContent,'정지');callback();assert.equal(e['.value'].textContent,'0.5');
 e['.play'].events.click();assert.equal(e['.play'].textContent,'재생');assert.equal(callback,null);
 assert(e['.metrics'].innerHTML.includes('Cuti reads'));
}
console.log('PASS: actual report JS initializes four studies; slider, view switch, play advance and stop verified offline.');

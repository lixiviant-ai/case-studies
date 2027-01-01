// Exercise every placement and preset in Node with a small DOM stand-in.
// This is a logic regression test. Check appearance separately in a browser.
const fs=require('node:fs'), path=require('node:path'), assert=require('node:assert/strict');
const html=fs.readFileSync(path.join(__dirname,'explore.html'),'utf8');
const actual=fs.readFileSync(path.join(__dirname,'results/placements.csv'),'utf8').trim().split(/\r?\n/).slice(1);
class Element {
 constructor(){this.children=[];this.attrs={}}
 appendChild(el){this.children.push(el)}
 insertCell(){const el=new Element();this.appendChild(el);return el}
 setAttribute(k,v){this.attrs[k]=String(v)}
 replaceChildren(){this.children=[]}
}
const el=Object.fromEntries([...html.matchAll(/ id="([^"]+)"/g)].map(m=>[m[1],new Element()]));
const buttons=[...html.matchAll(/data-h="(\d)"/g)].map(m=>Object.assign(new Element(),{dataset:{h:m[1]}}));
const doc={getElementById:k=>el[k],createElement:k=>new Element(),createElementNS:()=>new Element(),querySelectorAll:q=>{assert.equal(q,'button');return buttons}};
const code=html.match(/<script>([\s\S]*?)<\/script>/)[1];
new Function('document',code)(doc);
assert.equal(el.choice.children.length,56);
assert.equal(actual.length,56);
assert.equal(buttons.length,3);
for(const [i,line] of actual.entries()){
 const [keys,h,hits,,,p]=line.split(',');
 const v=keys.split(' ').join('');
 assert.equal(el.choice.children[i].value,v);
 el.choice.value=v;el.choice.onchange();
 assert.equal(el.pval.textContent,p);
 assert.equal(el.grid.children.length,256);
 assert.equal(el.grid.children.filter(x=>x.attrs.stroke!='none').length,+hits);
 assert.equal(el.rows.children[2].children[9].textContent,17);
 assert.equal(buttons.find(x=>x.attrs['aria-pressed']==='true').dataset.h,h);
}
for(const b of buttons){b.onclick();assert.equal(+el.pval.textContent,[2,16,24][+b.dataset.h]/256)}
console.log('PASS. All 56 choices, three presets, totals, displayed probabilities and tile counts.');

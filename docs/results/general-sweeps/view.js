// Display only. Sample the recorded boundary domains, never infer faces from proximity.
import { makeEvaluator } from '../../site/renderer.js';

const views = {
  tube: ['Spatial sweep', 0.76, 0.73, 'Three tangent bends change the plane of travel. A circular bore stays open through the full length.'],
  'square-round': ['Square to circle', 0.59, 0.47, 'Straight generators join a square to a rational circle. Four outer charts surround a regular core.'],
  'three-levels': ['Ruled loft through three sections', 0.79, 0.60, 'Two ruled intervals share the round middle section. The offset top and bottom sections are rectangular.'],
  plate: ['Plate with twelve openings', 0.26, 1.06, 'Circular and rectangular through holes share one planar partition. A partial join need not split the next chart.'],
};
const $ = id => document.getElementById(id);
const params = new URLSearchParams(location.search);
const key = Object.hasOwn(views, params.get('view')) ? params.get('view') : 'tube';
const [title, yaw, pitch, caption] = views[key];
const palette = ['#399c98','#e99452','#4e86ba','#e3bf60','#8c8bbd','#70ad80','#d57766','#79b8c5'];
const ratio = ([n,d]) => n/d;
const minus = (a,b) => a.map((v,i) => v-b[i]);
const cross = (a,b) => a.map((_,i) => a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]);
const unit = a => a.map(x => x/(Math.hypot(...a)||1));
const dot = (a,b) => a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const full = [[0,1],[1,1]];

function chart(p, index) {
  const knots = p.knots.map(k => k.map(ratio));
  const spans = knots.map(k => [...new Set(k)]);
  return { index, id:p.id, degrees:p.degrees, spans, evaluate:makeEvaluator({...p,knots}) };
}
function divisions(c, d, range) {
  const [a,b] = range.map(ratio);
  const breaks = [a,...c.spans[d].filter(x => a < x && x < b),b];
  // Keep the display of ruled surfaces smooth along the generators, too.
  const density = d === 2 && c.degrees[2] === 1 && c.degrees.some(x => x>1) ? 28 : 2;
  const n = c.degrees[d] === 1 ? density : d === 2 ? 3 : 28;
  const result = [];
  for (let i=1;i<breaks.length;i++) {
    const lo=breaks[i-1], hi=breaks[i];
    const ticks=Array.from({length:n},(_,j) => lo+(hi-lo)*j/n);
    result.push([...ticks,hi]);
  }
  return result;
}
// Axis order is inherited from the trivariate map after removing the face normal.
function face(c, axis, fixed, domain) {
  const axes = [0,1,2].filter(i => i!==axis);
  const [us,vs] = axes.map((d,i) => divisions(c,d,domain[i]));
  const patches = [];
  for (const u of us) for (const v of vs) {
    const grid = u.map(s => v.map(t => {
      const p=[s,t]; p.splice(axis,0,fixed);
      return c.evaluate(...p);
    }));
    patches.push({parent:c.index,grid});
  }
  return patches;
}
function camera(a,b) {
  const x = [Math.cos(a),Math.sin(a),0];
  const z = [Math.sin(a)*Math.cos(b),-Math.cos(a)*Math.cos(b),Math.sin(b)];
  return [x,cross(z,x),z];
}
function sectionFrame(c,t) {
  const p = c.evaluate(0,0,t);
  const z = unit(cross(minus(c.evaluate(1,0,t),p),minus(c.evaluate(0,1,t),p)));
  const x = unit(cross(Math.abs(z[1])<0.9 ? [0,1,0] : [0,0,1],z));
  return [x,cross(z,x),z];
}
function projection(patches, frame, w,h) {
  const low=[Infinity,Infinity], high=[-Infinity,-Infinity];
  for (const p of patches) for (const row of p.grid) for (const q of row) {
    for (let i=0;i<2;i++) {
      const x=dot(q,frame[i]); low[i]=Math.min(low[i],x); high[i]=Math.max(high[i],x);
    }
  }
  const k=.935*Math.min(w/(high[0]-low[0]),h/(high[1]-low[1]));
  const cx=(high[0]+low[0])/2, cy=(high[1]+low[1])/2;
  return q => [w/2+k*(dot(q,frame[0])-cx),h/2-k*(dot(q,frame[1])-cy),k*dot(q,frame[2])];
}
// Orthographic depth buffer: the same path works for interactive and headless rendering.
function paint(canvas, patches, frame, cut) {
  const w=canvas.width, h=canvas.height, ctx=canvas.getContext('2d');
  const image=ctx.createImageData(w,h), rgb=image.data;
  const depth=new Float64Array(w*h).fill(-Infinity);
  const tag=new Int32Array(w*h), owner=new Int32Array(w*h).fill(-1);
  const project=projection(patches,frame,w,h);
  const mode=$('mode').value;
  function triangle(a,b,c,base,patch,id) {
    const u=minus(b,a), v=minus(c,a);
    const det=u[0]*v[1]-u[1]*v[0];
    if (!det) return;
    const x0=Math.ceil(Math.min(a[0],b[0],c[0])), x1=Math.max(a[0],b[0],c[0]);
    const y0=Math.ceil(Math.min(a[1],b[1],c[1])), y1=Math.max(a[1],b[1],c[1]);
    for (let y=y0;y<=y1;y++) for (let x=x0;x<=x1;x++) {
      const i=((x-a[0])*v[1]-(y-a[1])*v[0])/det, j=((y-a[1])*u[0]-(x-a[0])*u[1])/det;
      if (i<0 || j<0 || i+j>1) continue;
      const at=y*w+x, z=a[2]+i*u[2]+j*v[2];
      if (z<=depth[at]) continue;
      depth[at]=z; owner[at]=id; tag[at]=mode==='spans' ? patch+1 : mode==='surface' ? 1 : id+1;
      const lighting=a[3]+i*u[3]+j*v[3];
      for (let k=0;k<3;k++) rgb[4*at+k]=base[k]*lighting;
      rgb[4*at+3]=255;
    }
  }
  patches.forEach(({parent,grid},patch) => {
    const colour=mode==='surface' ? '#62b3af' : palette[parent%palette.length];
    const base=colour.slice(1).match(/../g).map(x => parseInt(x,16));
    const points=grid.map(row => row.map(project));
    const rows=points.map((row,i) => row.map((point,j) => {
      if (cut) return [...point,1];
      const x=minus((points[i+1]||row)[j],(points[i-1]||row)[j]);
      const y=minus(row[j+1]||point,row[j-1]||point);
      const normal=unit(cross(x,y));
      const light=.62+.48*Math.abs(dot(normal,[-.28,.45,.85]));
      return [...point,light];
    }));
    for (let i=1;i<rows.length;i++) for (let j=1;j<rows[i].length;j++) {
      const [a,b]=rows[i-1].slice(j-1,j+1), [d,c]=rows[i].slice(j-1,j+1);
      triangle(a,b,c,base,patch,parent); triangle(a,c,d,base,patch,parent);
    }
  });
  for (let i=0;i<tag.length;i++) if (tag[i] && (tag[i-1]!==tag[i] || tag[i+1]!==tag[i]
    || tag[i+w]!==tag[i] || tag[i-w]!==tag[i] || Math.abs(depth[i]-depth[i+w])>15
    || Math.abs(depth[i]-depth[i+1])>15)) rgb.set([30,60,74,255],4*i);
  ctx.putImageData(image,0,0);
  canvas.onpointermove = event => {
    const b=canvas.getBoundingClientRect();
    const id=owner[Math.floor((event.clientY-b.top)*h/b.height)*w+Math.floor((event.clientX-b.left)*w/b.width)];
    $('pick').textContent=charts[id]?.id ?? 'Drag to rotate';
  };
}

let charts, skin, a=yaw, b=pitch;
function exterior() { paint($('solid'),skin,camera(a,b),false); }
function slice() {
  const t=Number($('station').value)/100;
  $('where').textContent='w = '+t.toFixed(2);
  const cut=charts.flatMap(c => face(c,2,t,[full,full]));
  paint($('section'),cut,sectionFrame(charts[0],t),true);
}
function setup(model) {
  const {body,section}=model;
  charts=body.parents.map(chart);
  const byId=new Map(charts.map(c => [c.id,c]));
  skin=body.boundary_regions.flatMap(({region:r}) => face(byId.get(r.parent),r.axis,+r.upper,r.domain));
  const count=charts.reduce((sum,c) => sum+c.spans.reduce((n,k) => n*(k.length-1),1),0);
  const proof=section.replay;
  $('title').textContent=title;
  $('number').textContent=`Study 0${Object.keys(views).indexOf(key)+1} / 04`;
  const intervals=proof.segment_knots.length-1;
  $('stats').textContent=`${charts.length} NURBS parents · ${count} knot spans · ${intervals} station interval${intervals>1?'s':''}`;
  $('caption').textContent=caption;
  $('proof').textContent=`${proof.method} geometry · ${proof.map.replaceAll('_',' ')} · κ₂ ≤ ${proof.limit}: ${proof.condition} · analysis ${proof.analysis}`;
  const repaint=() => { exterior(); slice(); };
  $('station').oninput=slice;
  $('mode').onchange=repaint;
  $('reset').onclick=() => { a=yaw; b=pitch; $('station').value=50; repaint(); };
  const canvas=$('solid');
  canvas.onpointerdown=e => canvas.setPointerCapture(e.pointerId);
  canvas.addEventListener('pointermove',e => {
    if (canvas.hasPointerCapture(e.pointerId)) { a-=e.movementX/160; b+=e.movementY/160; exterior(); }
  });
  canvas.onkeydown=e => {
    if (!e.key.startsWith('Arrow')) return;
    e.preventDefault();
    a+=.12*((e.key==='ArrowRight')-(e.key==='ArrowLeft'));
    b+=.12*((e.key==='ArrowUp')-(e.key==='ArrowDown')); exterior();
  };
  repaint(); document.body.dataset.ready=key;
}
if (params.has('poster')) document.body.classList.add('poster');
for (const [k,[label]] of Object.entries(views)) {
  const link=document.createElement('a'); link.href='?view='+k; link.textContent=label;
  if (k===key) link.setAttribute('aria-current','page'); $('demos').append(link);
}
$('native').href=key+'.model.json'; $('recipe').href=key+'.recipe.json'; $('step').href=key+'.step';
const sidecars=$('sidecars');
const load=sidecars ? Promise.resolve(JSON.parse(sidecars.textContent)[key]) : fetch($('native').href).then(r => r.json());
load.then(setup).catch(e => { $('title').textContent=e.message; throw e; });

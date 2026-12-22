// Analytic boundary witnesses on four non-draw designs. Never a certificate.
import { execFileSync } from 'node:child_process';
import { mkdtempSync, readFileSync, rmSync, writeFileSync } from 'node:fs';
import { tmpdir } from 'node:os';
import { join } from 'node:path';
import { fileURLToPath } from 'node:url';
import assert from 'node:assert/strict';

const [, , cli, occt, probe] = process.argv;
if (!probe) throw Error('Expected the station CLI, STEP mass reader and classification probe');
const dir = mkdtempSync(join(tmpdir(), 'station-pictures-'));
const file = name => fileURLToPath(new URL(name,import.meta.url));
const read = path => JSON.parse(readFileSync(path,'utf8'));
const call = (program,args,input) => execFileSync(program,args,{encoding:'utf8',input}).trim();
const map = ([x,y,z]) => [2*z+13,2*x-23,2*y+41];
const close = (x,y) => Math.abs(x-y)<=2e-7*Math.max(1,Math.abs(y));

// Square side at 30%, paired with the circular rail by its half-angle law.
const theta = Math.atan2(-20,-21)+2*Math.atan(.3);
const mid = [(-8.8+15*Math.cos(theta))/2,(-22+15*Math.sin(theta))/2,16];
// First bend: local cos = 3/5 and sin = 4/5. Bore direction (3/5,4/5).
const bend = [11.2,0,46.4], normal = [.36,.8,-.48];
// Each pair gives a point ON the design and a vector INTO material.
const witnesses = {
  'square-round': [[mid,[0,1,0]],[[7,-2,32],[0,0,-1]],[[13,.5,0],[0,0,1]]],
  'three-levels': [[[20,1,46],[0,0,-1]],[[17,1,0],[0,0,1]],
                   [[6.8,6.4,20],[.6,.8,0]],[[9.8,10.4,20],[-.6,-.8,0]]],
  plate: [[[18.2,19.6,3.8],[.6,.8,0]],[[52,15,3.8],[1,0,0]],
          [[112,20,3.8],[-1,0,0]],[[3.3,4.7,8],[0,0,-1]]],
  tube: [[bend.map((x,i) => x+7*normal[i]),normal],[[17.2,2,38.4],[-.6,0,.8]],
         [[100.4,79.5,102],[0,0,-1]],[[8.5,.4,0],[0,0,1]]],
};
function transform(recipe) {
  recipe.frame={origin:map([0,0,0]),axes:[[0,1,0],[0,0,1],[1,0,0]]};
  const move=s => {
    s.height_mm*=2;
    for (const loop of [s.outer,...s.operations]) {
      if (loop.z_interval_mm) loop.z_interval_mm=loop.z_interval_mm.map(x=>2*x);
      for (const p of loop.vertices ?? loop.nurbs_entities[0].controls) {p[0]*=2; p[1]*=2;}
    }
  };
  const law=recipe.law;
  if (law.section) move(law.section);
  for (const l of law.levels ?? []) {l.height*=2; move(l.section);}
  if (law.length) law.length*=2;
  for (const s of law.steps ?? []) s.kind==='arc' ? s.radius*=2 : s.length*=2;
  return recipe;
}
function inspect(step, points, change) {
  const tests=points.flatMap(([p,d]) => [-1,1].map(sign => {
    const x=change(p.map((q,i) => q+sign*.001*d[i]));
    return [...x,Number(sign>0)].join(' ');
  }));
  assert.equal(Number(call(probe,[step],tests.join('\n')+'\n')), tests.length);
  const mass=call(occt,[step]).split(/\s+/).map(Number);
  assert.ok(mass.length===4 && mass.every(Number.isFinite));
  return mass;
}
try {
  for (const [name,points] of Object.entries(witnesses)) {
    const [volume,...centre]=inspect(file(name+'.step'),points,x=>x);
    const design=join(dir,'copy.recipe.json'), model=join(dir,'copy.json'), step=join(dir,'copy.step');
    writeFileSync(design,JSON.stringify(transform(read(file(name+'.recipe.json')))));
    const {certificate}=JSON.parse(call(cli,['compile-station-solid',design,model]));
    assert.equal(certificate.condition,'certified');
    assert.ok(JSON.parse(call(cli,['audit-native-feature',model,step])).definition_reproduces_body);
    const measured=inspect(step,points,map);
    const expected=[8*volume,...map(centre)];
    assert.ok(measured.every((x,i)=>close(x,expected[i])),`${name}: ${measured} vs ${expected}`);
    console.log(`${name}: ${4*points.length} classifications; volume and centroid transform OK`);
  }
} finally { rmSync(dir,{recursive:true}); }

// Read observations only. Do not construct, classify or replace a missing output.
import { readFileSync } from 'node:fs';

const samples = [
  ['L1-0c07184d', ['edge + grid',168], ['star',120]],
  ['L2-c296fc0e', ['pair',50]],
  ['L3-113c5872', ['moderate',50], ['strong',50], ['named',10]],
  ['L4-232d271a', ['tight',50], ['wide',50]],
  ['L5-0d4e3859', ['extrusion',20], ['revolution',20], ['loft',20], ['sweep',20]],
];
function stats(values, divisor=1) {
  const a = values.slice().sort((x,y) => x-y);
  const m = (a[Math.floor((a.length-1)/2)] + a[Math.floor(a.length/2)]) / 2;
  return `${m/divisor} / ${a.at(-1)/divisor}`;
}
console.log('| Draw | Cases | OK | Time (ms) | Parents | Spans | Controls |');
console.log('|---|---|---:|---:|---:|---:|---:|');
for (const [draw, ...strata] of samples) {
  const rows = readFileSync(new URL(`${draw}.tsv`, import.meta.url), 'utf8').trimEnd().split('\n');
  const count = strata.reduce((n,[,size]) => n+size,0);
  const ids = new Set(), keys = new Set();
  const parsed = rows.map(row => {
    const [tag,index,key,elapsed,result,...extra] = row.split('\t');
    const id = Number(index), us = Number(elapsed);
    if (tag !== 'ROW' || !Number.isInteger(id) || id<0 || id>=count || ids.has(id) || keys.has(key)
        || !Number.isInteger(us) || us<0 || !result || extra.length) throw Error(`Malformed ${draw}: ${row}`);
    ids.add(id); keys.add(key);
    const match = /^Ok\(\((\d+), (\d+), (\d+)\)\)$/.exec(result);
    if (!match && !result.startsWith('Err(')) throw Error(`Unknown result: ${result}`);
    return {family:key.split('/')[0], us, sizes:match && match.slice(1).map(Number)};
  });
  if (ids.size!==count) throw Error(`Missing row: ${draw}`);
  for (const [label,total] of strata) {
    const group = parsed.filter(r => label.split(' + ').includes(r.family));
    if (group.length!==total) throw Error(`Wrong denominator: ${draw}/${label}`);
    const ok = group.filter(r => r.sizes);
    const ms = stats(group.map(r => r.us),1000);
    const geometry = [0,1,2].map(j => stats(ok.map(r => r.sizes[j])));
    console.log(`| ${draw.slice(0,2)} | ${label} | ${ok.length}/${total} | ${ms} | ${geometry.join(' | ')} |`);
  }
}

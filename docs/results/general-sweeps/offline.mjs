// Build a double-clickable local copy, without a web server or remote assets.
import { copyFileSync, mkdirSync, readFileSync, writeFileSync } from 'node:fs';
import { join } from 'node:path';

const dir = process.argv[2];
if (!dir) throw Error('Provide a new output directory');
mkdirSync(dir);
const src = file => new URL(file,import.meta.url);
const read = file => readFileSync(src(file),'utf8');
const moduleURL = code => 'data:text/javascript;base64,'+Buffer.from(code).toString('base64');
const renderer = read('../../site/renderer.js').replace(/\.\/triangle-surface\.js\?v=[0-9a-f]+/,
  moduleURL(read('../../site/triangle-surface.js')));
const viewer = read('view.js').replace('../../site/renderer.js',moduleURL(renderer));
const bodies = {};
for (const name of ['plate','square-round','three-levels','tube']) {
  for (const suffix of ['model.json','recipe.json','step','png']) {
    const key = `${name}.${suffix}`;
    copyFileSync(src(key),join(dir,key));
  }
  bodies[name] = JSON.parse(read(`${name}.model.json`));
}
const data = JSON.stringify(bodies).replaceAll('<','\\u003c');
const gallery = read('index.html').replace('<script type="module" src="view.js"></script>',
  () => `<script id="sidecars" type="application/json">${data}</script>\n<script type="module" src="${moduleURL(viewer)}"></script>`);
writeFileSync(join(dir,'index.html'),gallery);

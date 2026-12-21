Change a fillet without rewiring the solid
==========================================

Can we reduce an outer radius from 2 to 0.51 mm and still pair every
cell and every oriented face with its predecessor? Test this on **C5**,
the worked example with two intersecting cubic openings. We will build a
revision, save it, reopen it, edit it and compare the two solids. No GUI,
private key, installed companion, STEP import or mechanical solver is needed.
For a smaller first run start with :doc:`first-volume`.

.. figure:: ../reference/images/c5-native.png
   :class: plate
   :alt: Outside and inside of the rounded stock. The transverse opening meets the through wall along a closed red curve.

   Locate the outer round before changing it. The small bevel at the mouth
   of the lateral cut is a **different operation**. The cut ends inside the
   part. Hiding the stock lets us see how the two cut walls meet.

1. Start with the design
------------------------

Use Bash from the repository root and Python 3.11 or newer. Keep assertions
on. Allow several minutes and space for two large JSON files (over 200 MB
combined) plus temporary files. Use a fresh directory, not a desktop profile.
If needed, prepare a virtual environment:

.. code-block:: bash

   python3 -m venv build/cross-env
   source build/cross-env/bin/activate
   python -m pip install 'numpy>=1.26' scipy gmpy2 networkx

Run the following blocks in **one shell**. The zip contains a source
history, not a ready-to-use shared revision. Read its four editable rows.
The through contour belongs to the base extrusion.

.. code-block:: bash

   export PYTHONPATH="$PWD:$PWD/scripts/experiments/recipe_hex"
   export RUN="$PWD/build/cross-lesson"
   mkdir -p build && mkdir "$RUN"
   python - <<'PY'
   import json, os
   from pathlib import Path
   from zipfile import ZipFile
   from cross_native import compile_native, design, encode
   from src.nurbs_body.patch_step import step
   with ZipFile('docs/results/opening-bevel-fit/inputs.zip') as archive:
       source = json.loads(archive.read('feature.json'))
   for name, owner, row in design(source):
       print(name, owner, {k: float(v) for k, v in row.items()}, flush=True)
   part, cells, report = compile_native(source)
   root = Path(os.environ['RUN'])
   (root/'original.json').write_bytes(encode(part))
   (root/'outside.step').write_text(step(part['body']))
   print(report['parents'], len(cells), report['paired_faces'])
   PY

Look for height **50**, depth **40**, radius **2** and equal setbacks
**0.25** mm. Then identify **64** persistent parents, **6,574** extracted
hexahedra and **18,354** paired faces. Open ``outside.step`` in a viewer
if you wish. Put it aside: the next command needs only ``original.json``.
These are local scratch names, not registered desktop sidecar names.

2. Reopen and shrink the round
-------------------------------

Predict which cells move. The circle must stay tangent to the top and the
wall. Its centre moves towards the corner, but what happens to the *length*
of the remaining straight part? See the two diagrams below after running
this block. The low-level edit API takes **integer nanometres**, despite
the ``_mm`` suffix on the dimension key. Enter **0.51 mm** in a user form,
**510000** in this Python call. Do not edit the serialized controls.

.. code-block:: bash

   python - <<'PY'
   import json, os
   from pathlib import Path
   from cross_native import compile_edit, encode, same_layout
   root = Path(os.environ['RUN'])
   saved = (root/'original.json').read_bytes()
   before = json.loads(saved)
   after, cells, report = compile_edit(before, {'radius_mm': 510000})
   assert saved == encode(before)
   assert before['body_digest'] != after['body_digest']
   assert same_layout(before['body'], after['body'])
   assert report['lower_det'] > 0 and report['upper_kappa'] <= 50
   print(report['parents'], len(cells), report['paired_faces'])
   print(report['lower_det'], report['upper_kappa'])
   (root/'smaller.json').write_bytes(encode(after))
   PY

Expect the same counts, a positive determinant bound (about **0.02318**)
and an upper condition bound near **49.84**. These bounds refer to the
unit span maps, not to an elastic stiffness matrix. See :doc:`why size
and distortion differ <../explanation/regular-maps>`. If the dimension or
layout is refused, leave the original in place. Compiling a new recipe
with a different initial partition is not an edit of that revision.

.. figure:: ../reference/images/round-transport.png
   :class: atlas
   :alt: The centre and inner junction both travel along the bisector. Redistributing the twelve intervals prevents two long end cells when the arc shrinks.

   Less arc leaves **more** straight edge. Compare the first interval with
   the interior cuts fixed and after redistribution. The red strip is a
   rejected construction, not a permitted fallback.

3. Prove more than equal counts
--------------------------------

Reopen both files. Build an independent pairing of span faces, check it
against the saved interfaces and ask for an oriented correspondence with
no label changes. Only then count the unchanged rational maps.

.. code-block:: bash

   python - <<'PY'
   import json, os
   from pathlib import Path
   import numpy as np
   from cross_native import compile_native, definition
   from cross_incidence import generators, incidence
   from cross_connectivity import compare
   def inspect(name):
       m = json.loads((Path(os.environ['RUN'])/name).read_bytes())
       _, blocks, _ = compile_native(m, replay=True)
       graph = incidence(m['body'], blocks, generators(definition(m)[1]))
       return graph, blocks
   a, old = inspect('original.json')
   b, new = inspect('smaller.json')
   match = next(w for w in compare(a, b)['fine'] if not w['changes'])
   pairs = [(i+k, j+k) for i, j, n in match['cell_runs'] for k in range(n)]
   assert len(pairs) == len(a) == len(b)
   print('Equal nets:', sum(np.array_equal(old[i].net, new[j].net) for i, j in pairs))
   PY

Expect **5,994** equal nets, not 6,574. A moved map need not have changed
neighbours. An unmoved map can have a changed displacement basis. Neither
count tells you which integrals can be reused. Continue with
:doc:`../explanation/round-and-reuse` or :doc:`solve the original revision
<shared-study>`. The script has not installed or signed a document.

"""Independent quadratic tetrahedral reference: Gmsh mesh of the exported STEP file, solved by Code_Aster.

usage: python code_aster_case.py CASE.json PART.step WORKDIR   (Python of an environment with code-aster and gmsh)
"""
import json, re, subprocess, sys, time
from pathlib import Path
import gmsh

PROFILE = next(Path(sys.prefix).rglob('share/aster/profile.sh'), None) or next(Path(sys.prefix).rglob('profile.sh'))
COMM = '''import json
from code_aster.Commands import *
from code_aster import CA
CA.init()
case = json.load(open({case!r})); area = json.load(open({area!r}))
MA = LIRE_MAILLAGE(FORMAT='ASTER', UNITE=20)
MA = MODI_MAILLAGE(reuse=MA, MAILLAGE=MA, ORIE_PEAU=_F(GROUP_MA_PEAU=tuple(case['sets'])))
MO = AFFE_MODELE(MAILLAGE=MA, AFFE=_F(GROUP_MA=('PART',) + tuple(case['sets']), PHENOMENE='MECANIQUE', MODELISATION='3D'))
ST = DEFI_MATERIAU(ELAS=_F(E=case['young'], NU=case['poisson']))
CM = AFFE_MATERIAU(MAILLAGE=MA, AFFE=_F(TOUT='OUI', MATER=ST))
out = []
for step in case['steps']:
    fix = [_F(GROUP_MA=s['set'], **{{k: float(v) for k, v in zip(('DX', 'DY', 'DZ'), s['values']) if v is not None}}) for s in step['supports']]
    args = dict(MODELE=MO, DDL_IMPO=fix)
    p = [_F(GROUP_MA=l['set'], PRES=l['pressure']) for l in step['loads'] if 'pressure' in l]
    f = [_F(GROUP_MA=l['set'], FX=l['force'][0]/area[l['set']], FY=l['force'][1]/area[l['set']], FZ=l['force'][2]/area[l['set']]) for l in step['loads'] if 'force' in l]
    if p: args['PRES_REP'] = p
    if f: args['FORCE_FACE'] = f
    CH = AFFE_CHAR_MECA(**args)
    RE = MECA_STATIQUE(MODELE=MO, CHAM_MATER=CM, EXCIT=_F(CHARGE=CH), SOLVEUR=_F(METHODE='MUMPS', GESTION_MEMOIRE='AUTO'))
    RE = CALC_CHAMP(reuse=RE, RESULTAT=RE, CONTRAINTE=('SIEF_ELGA', 'SIGM_NOEU'), CRITERES='SIEQ_NOEU')
    EN = POST_ELEM(RESULTAT=RE, ENER_POT=_F(TOUT='OUI'))
    pts = []
    for i in range(len(case['points'])):
        row = {{}}
        for name, cham, cmp in (('displacement', 'DEPL', ('DX', 'DY', 'DZ')), ('stress', 'SIGM_NOEU', ('SIXX', 'SIYY', 'SIZZ', 'SIXY', 'SIXZ', 'SIYZ'))):
            T = POST_RELEVE_T(ACTION=_F(OPERATION='EXTRACTION', INTITULE='P', RESULTAT=RE, NOM_CHAM=cham, GROUP_NO='P%d' % i, NOM_CMP=cmp)).EXTR_TABLE().values()
            row[name] = [T[c][0] for c in cmp]
        pts.append(row)
    U = RE.getField('DEPL', 1).toSimpleFieldOnNodes().getValues()[0]
    out.append(dict(step=step['name'], energy=EN.EXTR_TABLE().values()['TOTALE'][0], umax=float((U[:, :3]**2).sum(axis=1).max()**.5), points=pts))
json.dump(out, open({out!r}, 'w'))
CA.close()
'''
def names(step):
    """Face names in the order of the closed shell."""
    t = Path(step).read_text(); face = dict(re.findall(r"#(\d+)\s*=\s*ADVANCED_FACE\s*\(\s*'((?:[^']|'')*)'", t))
    shell = re.search(r"(?:CLOSED|OPEN)_SHELL\s*\(\s*'[^']*'\s*,\s*\(([^)]*)\)", t).group(1)
    return [face[i] for i in re.findall(r'#(\d+)', shell)]
def sharp(g, supports, owner):
    """Curves around the supports and concave edges: the places that the spline grids refine as well."""
    keep = []; vol = g.getEntities(3)[0][1]; box = g.getBoundingBox(-1, -1); eps = 1e-4*max(box[i+3]-box[i] for i in range(3))
    for _, c in g.getEntities(1):
        near = [int(t) for t in g.getAdjacencies(1, c)[0]]
        if any(owner[t] in supports for t in near): keep.append(c); continue
        if len(near) != 2: continue
        a, b = g.getParametrizationBounds(1, c); x = g.getValue(1, c, [(a[0]+b[0])/2]); n = []
        for t in near:
            v = g.getNormal(t, g.getParametrization(2, t, x)); n.append(list(v))
        if abs(sum(n[0][i]*n[1][i] for i in range(3))) > .98: continue
        # material fills three of the four sectors of a concave edge
        inside = [[g.isInside(3, vol, [x[i]+eps*(p*n[0][i]+r*n[1][i]) for i in range(3)]) for p in (1, -1)] for r in (1, -1)]
        if sum(map(sum, inside)) == 3: keep.append(c)
    return keep
def mesh(case, step, size, mail, graded):
    gmsh.initialize(); gmsh.option.setNumber('General.Terminal', 0); g = gmsh.model
    g.occ.importShapes(step); g.occ.synchronize()
    label = names(step); faces = g.getEntities(2); assert len(faces) == len(label), (len(faces), len(label))
    owner = {t: label[i] for i, (_, t) in enumerate(faces)}
    pts = [g.occ.addPoint(*p) for p in case['points']]
    if pts:
        body = g.getEntities(3); g.occ.fragment(body, [(0, p) for p in pts])
        g.occ.synchronize()
        old = {t: owner[t] for t in owner}; new = {}
        for _, t in g.getEntities(2):
            if t in old: new[t] = old[t]
            else: raise SystemExit('face tags changed')
        owner = new
    gmsh.option.setNumber('Mesh.MeshSizeMax', size); gmsh.option.setNumber('Mesh.MeshSizeMin', size/12); gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', 16)
    gmsh.option.setNumber('Mesh.ElementOrder', 2); gmsh.option.setNumber('Mesh.HighOrderOptimize', 1)
    if graded:
        sup = {b['set'] for st in case['steps'] for b in st['supports']}
        f = g.mesh.field; d = f.add('Distance'); f.setNumbers(d, 'CurvesList', sharp(g, sup, owner)); f.setNumber(d, 'Sampling', 60)
        t = f.add('Threshold'); f.setNumber(t, 'InField', d); f.setNumber(t, 'SizeMin', size/8); f.setNumber(t, 'SizeMax', size); f.setNumber(t, 'DistMin', 0); f.setNumber(t, 'DistMax', size); f.setAsBackgroundMesh(t)
    g.mesh.generate(3)
    n, x, _ = g.mesh.getNodes(); x = x.reshape(-1, 3); area = {s: 0. for s in case['sets']}
    with open(mail, 'w') as f:
        used = set(); T = g.mesh.getElementsByType(11)[1].reshape(-1, 10); used.update(map(int, T.ravel()))
        f.write('TITRE\nbench\nFINSF\nCOOR_3D\n'); f.writelines(f'N{a} {p[0]:.14e} {p[1]:.14e} {p[2]:.14e}\n' for a, p in zip(n, x) if int(a) in used); f.write('FINSF\nTETRA10\n')
        for i, e in enumerate(T): f.write(f'V{i} ' + ' '.join(f'N{a}' for a in e[:7]) + '\n ' + ' '.join(f'N{e[k]}' for k in (7, 9, 8)) + '\n')
        f.write('FINSF\nTRIA6\n'); groups = {}; k = 0
        for s in case['sets']:
            for t, l in owner.items():
                if l != s: continue
                area[s] += g.occ.getMass(2, t)
                for e in g.mesh.getElementsByType(9, t)[1].reshape(-1, 6): f.write(f'S{k} ' + ' '.join(f'N{a}' for a in e) + '\n'); groups.setdefault(s, []).append(f'S{k}'); k += 1
        f.write('FINSF\n')
        groups['PART'] = [f'V{i}' for i in range(len(T))]
        for s, l in groups.items():
            f.write(f'GROUP_MA\n{s}\n'); f.writelines(' '.join(l[i:i+7]) + '\n' for i in range(0, len(l), 7)); f.write('FINSF\n')
        for i, p in enumerate(pts):
            a = min(zip(((x-case['points'][i])**2).sum(axis=1), n)); assert a[0] < 1e-12, a; f.write(f'GROUP_NO\nP{i}\nN{a[1]}\nFINSF\n')
        f.write('FIN\n')
    vol = sum(g.occ.getMass(3, t) for _, t in g.getEntities(3)); gmsh.finalize()
    return len(used)*3, vol, area
def main():
    case = json.loads(Path(sys.argv[1]).read_text()); work = Path(sys.argv[3]).resolve(); work.mkdir(parents=True, exist_ok=True)
    # the STEP file carries one name per set: the set name
    for graded, i, size in [(k, i, round(z*(1.8 if k else 1), 4)) for k in (False, True) for i, z in enumerate(case['tet'])]:
        w = work/f"{case['name']}_{'g' if graded else 'u'}{i}"; w.mkdir(exist_ok=True); dof, vol, area = mesh(case, sys.argv[2], size, w/'fort.20', graded)
        if dof > 700000: print(json.dumps(dict(case=case['name'], method='Code_Aster', size=size, graded=graded, unknowns=dof, skipped='memory')), flush=True); continue
        (w/'area.json').write_text(json.dumps(area)); out = w/'out.json'; out.unlink(missing_ok=True)
        (w/'c.comm').write_text(COMM.format(case=str(Path(sys.argv[1]).resolve()), area=str(w/'area.json'), out=str(out)))
        t = time.time(); r = subprocess.run(['bash', '-c', '. "$1"; exec "$2" c.comm --memory=5500 --tpmax=1500', '-', str(PROFILE), sys.executable], cwd=w, capture_output=True, text=True); dt = time.time()-t
        if not out.exists(): print(json.dumps(dict(case=case['name'], method='Code_Aster', size=size, unknowns=dof, failed=(r.stdout+r.stderr)[-1500:])), flush=True); continue
        for big in ('fort.20', 'glob.1', 'vola.1', 'pick.code_aster.objects'): (w/big).unlink(missing_ok=True)
        for row in json.loads(out.read_text()): print(json.dumps(dict(case=case['name'], method='Code_Aster TETRA10', graded=graded, size=size, unknowns=dof, volume=vol, seconds=dt, **row)), flush=True)
if __name__ == '__main__': main()

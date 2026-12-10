"""Compare Rust Q2 nodal fields to the archived independent G+Smo and MFEM solutions.

Run in an extracted chamfer-reception.zip with the Rust result path as argument.
The helper render_solution.py in the archive evaluates physical fields using
SciPy B-splines on the original homogeneous geometry.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path.cwd()))
from render_solution import evaluate, tensor, write_vtu


def read(name):
    return json.loads(Path(name).read_text())


def keyed(c):
    return c['patch'], tuple(map(tuple, c['domain']))


def main():
    rust = read(sys.argv[1])
    q = rust['q']
    mfem = read(f'mfem-q{q}.json')
    gismo = read(f'gismo-q{q}.json')
    body = read('body.json')
    job = read('job.json')
    material = job['material']
    E, nu = material['young_mpa'], material['poisson']
    parents = {p['id']: p for p in body['parents']}
    ordinal = {p['native_parent_id']: p['gismo_id'] for p in read('geometry-map.json')['parents']}
    mfem_cells = {keyed(c): c for c in mfem['sampled_cells']}
    lag = np.array([[1, 0, 0], [.25, .5, .25], [0, 0, 1]])
    samples = mfem['map_samples']
    cells, displacement_errors, stress_errors = [], [], []
    affine_interpolation_errors = []
    node_errors = {'mfem': [], 'gismo': []}
    assert [rust[k] for k in ('scalar_dofs', 'vector_dofs', 'free_dofs')] == [120,360,288]
    assert len(mfem_cells) == len(rust['sampled_cells']) == 8
    for rc in rust['sampled_cells']:
        name = rc['native_parent_id']
        ix, domain = ordinal[name], rc['domain']
        parent = parents[name]
        mc = mfem_cells[ix, tuple(map(tuple, domain))]
        coeff = np.asarray(gismo['patch_displacements_mm'][ix]).reshape(*gismo['patch_field_shapes'][ix], 3)
        cuts = []
        for knots, (a, b) in zip(parent['knots'], domain):
            k = sorted({n / d for n, d in knots}).index(a)
            cuts.append(slice(2*k,2*k+3))
            assert sorted({n/d for n,d in knots})[k+1] == b
        gnodes = tensor([lag]*3, coeff[tuple(cuts)]).reshape(27,3)
        nodes = np.array(rc['u_mm'])
        node_errors['mfem'].append(np.max(abs(nodes - mc['u_mm'])))
        node_errors['gismo'].append(np.max(abs(nodes - gnodes)))
        cell = dict(parent=name, bounds=domain, u=nodes.tolist())
        cells.append(cell)
        # Position against its Q2 interpolant. Physical affine completeness
        # on a rational geometry is an independent property of this field.
        xyz_nodes = evaluate(cell, parent, np.array([0., .5, 1.]), E, nu)[0]
        xy_cell = dict(cell, u=xyz_nodes.reshape(27,3).tolist())
        for s in samples:
            if keyed(mfem['sampled_cells'][s['cell']]) != keyed(mc):
                continue
            t = np.array(s['uvw'])
            _, u, _, stress, _ = evaluate(cell, parent, t, E, nu)
            p, interp, *_ = evaluate(xy_cell, parent, t, E, nu)
            target = (0,1,2)
            affine_interpolation_errors.append(np.max(abs(p[target]-interp[target])))
            S = stress[target]
            mandel = [S[0,0], S[1,1], S[2,2], np.sqrt(2)*S[1,2], np.sqrt(2)*S[0,2], np.sqrt(2)*S[0,1]]
            displacement_errors.append(np.max(abs(u[target]-s['u_mm'])))
            stress_errors.append(np.max(abs(np.array(mandel)-s['stress_mandel_mpa'])))
    assert len(stress_errors) == len(samples) == 24
    errors = dict(q=q, energy_n_mm=rust['strain_energy_n_mm'], relative_residual=rust['relative_residual'],
                  max_nodal_difference_mm={k:float(max(v)) for k,v in node_errors.items()},
                  max_mfem_stress_difference_mpa=float(max(stress_errors)),
                  max_mfem_displacement_difference_mm=float(max(displacement_errors)),
                  max_position_interpolation_error_mm=float(max(affine_interpolation_errors)))
    for ref, label in ((mfem,'mfem'),(gismo,'gismo')):
        errors[f'relative_energy_difference_{label}'] = abs(rust['strain_energy_n_mm']/ref['strain_energy_n_mm']-1)
        assert errors[f'relative_energy_difference_{label}'] < 1e-6
    errors['max_reaction_difference_n'] = float(np.max(abs(np.array(rust['reaction_force_n']) - mfem['reaction_force_n'])))
    assert max(map(max,node_errors.values())) < 1e-10
    assert max(stress_errors) < 1e-7 and errors['max_reaction_difference_n'] < 1e-6
    assert max(affine_interpolation_errors)>1e-5
    print(json.dumps(errors, indent=2))
    if q == 24:
        write_vtu(body, cells, material, 9, 'rust.vtu')


if __name__ == '__main__':
    main()

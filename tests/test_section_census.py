"""Independent checks of the offline census, not planner qualification."""
from copy import deepcopy
from random import Random
import unittest

from scripts.experiments.section_census import build, measure as oracle
from scripts.experiments.section_census.cases import recipe, transform


def prism(job):
    p = job['outer']['vertices']
    controls = [[*p[i], z, 1] for i in (0, 3, 1, 2) for z in (0, job['height_mm'])]
    return dict(parents=[dict(shape=[2]*3, degrees=[1]*3, controls=controls,
                              knots=[[[0, 1]]*2 + [[1, 1]]*2]*3)])


class SectionCensus(unittest.TestCase):
    def test_digest_and_inputs(self):
        jobs = build.corpus()
        self.assertEqual(len(jobs), 502)
        for job in jobs.values():
            v2 = build.section(job)
            self.assertEqual(job['height_mm'], v2['height_mm'])
            self.assertEqual(job['outer']['vertices'], v2['outer']['vertices'])
            for cut, op in zip(job['cuts'], v2['operations'], strict=True):
                self.assertEqual(cut, {k: op[k] for k in cut})

    def test_closed_threshold_and_similarities(self):
        rng = Random(231212)
        for height in [50, 51, *(rng.randint(1, 160) for _ in range(50))]:
            job = recipe([], height, [(0, 0), (1, 0), (1, 1), (0, 1)])
            for args in [(1, 0, 0, 0), (0, 1, -3, 5), (3, 4, 7, 11)]:
                part = transform(job, *args)
                data = oracle.measure(part, prism(part))
                self.assertEqual((data['angle'], data['plane'], data['volume']), (1, 1, height))
                self.assertEqual(data['k50'] == 'pass', height <= 50)

    def test_angle_versus_scale_and_singular_boundary(self):
        for x in [1, 40, 1000]:
            g = oracle.gram([(0, 0), (x, 0), (x+3, 4), (3, 4)], 4)
            self.assertEqual(oracle.ceilings(list(g))[0], 2)
        flat = recipe([], 1, [(0, 0), (1, 0), (2, 0), (0, 1)])
        data = oracle.measure(flat, prism(flat))
        self.assertEqual((data['regular'], data['k50']), ('boundary-singular', 'violation'))

    def test_mismatch_and_unsupported_are_not_passes(self):
        part = recipe([], 1, [(0, 0), (2, 0), (2, 2), (0, 2)])
        body = prism(part)
        with self.assertRaises(ValueError):
            oracle.measure(dict(part, height_mm=2), body)
        with self.assertRaises(ValueError):
            oracle.measure(part, dict(parents=body['parents']*2))
        for marker in ('degree', 'weight', 'fold'):
            bad = deepcopy(body)
            p = bad['parents'][0]
            if marker == 'degree':
                p['degrees'] = [1, 2, 1]
            elif marker == 'weight':
                p['controls'][0][3] = 2
            else:
                for c in p['controls'][-2:]:
                    c[0] = -1
            with self.assertRaises(ValueError if marker == 'fold' else oracle.Unsupported):
                oracle.measure(part, bad)


class RestrictionIdentity(unittest.TestCase):
    def test_control_and_knot_tampering(self):
        from scripts.experiments.section_census.refinement import parent
        a = prism(recipe([], 2, [(0, 0), (100, 0), (100, 1), (0, 1)]))['parents'][0]
        a['id'] = 'parent'
        b = dict(a, shape=[3, 2, 2], knots=[[[0, 1], [0, 1], [1, 2], [1, 1], [1, 1]], *a['knots'][1:]],
                 controls=[[x, y, z, 1] for x in (0, 50, 100) for y in (0, 1) for z in (0, 2)])
        parent(a, b, 1)
        for kind in ('point', 'knot', 'identity', 'layers'):
            bad = deepcopy(b)
            if kind == 'point':
                bad['controls'][5][0] += 1
            elif kind == 'knot':
                bad['knots'][0][2] = [1, 3]
            elif kind == 'identity':
                bad['id'] = 'replaced'
            with self.assertRaises(ValueError):
                parent(a, bad, 2 if kind == 'layers' else 1)


class WallIdentity(unittest.TestCase):
    def test_exact_identity_and_domain_tampering(self):
        from scripts.experiments.section_census.search import walls
        job = recipe([], 7, [(2, 1), (12, 4), (10, 9), (0, 6)])
        for motion in [(1, 0, 0, 0), (0, 1, -3, 5), (3, 4, 7, 11)]:
            part = transform(job, *motion)
            body = prism(part)
            body['parents'][0]['id'] = 'prism'
            regions = body['boundary_regions'] = []
            for i, (axis, upper) in enumerate([(1, False), (0, True), (1, True), (0, False)]):
                for a, b in ((0, 1), (1, 2)):
                    regions.append(dict(region=dict(parent='prism', axis=axis, upper=upper,
                                                    domain=[[[a, 2], [b, 2]], [[0, 1], [1, 1]]]),
                                        lineage=dict(operation_id='s-op', role='lateral',
                                                     sketch_entity_id='stock-e'+str(i))))
            self.assertEqual(walls(part, body), 8)
            for failure in ('edge', 'operation', 'endpoint', 'duplicate', 'missing', 'cap'):
                bad = deepcopy(body)
                pieces = bad['boundary_regions']
                if failure == 'edge':
                    pieces[0]['lineage']['sketch_entity_id'] = 'stock-e1'
                elif failure == 'operation':
                    pieces[0]['lineage']['operation_id'] = 'neighbor'
                elif failure == 'endpoint':
                    pieces[0]['region']['domain'][0][1] = [1, 3]
                elif failure == 'duplicate':
                    pieces.append(pieces[0])
                elif failure == 'cap':
                    pieces[0]['region']['axis'] = 2
                else:
                    pieces.pop()
                with self.assertRaises(ValueError):
                    walls(part, bad)


class WholeWallInventory(unittest.TestCase):
    def test_set_identity_and_obstruction(self):
        from scripts.experiments.section_census import bridge_oracle as oracle
        from scripts.experiments.section_census.cases import box
        roots = build.corpus()
        far = roots['offset']
        expected = oracle.inventory(far)
        self.assertIn((('cut0-e1', 'cut1-e2'),), expected)
        self.assertEqual(len(expected), 3)
        for motion in [(0, 1, -3, 5), (3, 4, 7, 11)]:
            self.assertEqual(expected, oracle.inventory(transform(far, *motion)))
        self.assertEqual(oracle.inventory(roots['notch-11']), set())
        third = recipe([box(20, 45, 10, 22), box(118, 45, 10, 22), box(76, 52, 4, 5)])
        self.assertNotIn((('cut0-e1', 'cut1-e3'),), oracle.inventory(third))
        groups = sorted(expected)
        oracle.check(expected, dict(limited=False, sets=groups))
        for bad in (groups[:-1], groups+groups[:1], groups[:2] + [(('cut0-e1', 'cut1-e1'),)]):
            with self.assertRaises(ValueError):
                oracle.check(expected, dict(limited=False, sets=bad))
        with self.assertRaises(ValueError):
            oracle.check(expected, dict(limited=True, sets=groups))


class SectionMotion(unittest.TestCase):
    def test_strict_alternatives_and_exact_homogeneous_motion(self):
        from scripts.experiments.section_census.motion_audit import MOTION, FIELDS, changes, same_net
        job = recipe([], 7, [(2, 1), (12, 4), (10, 9), (0, 6)])
        old, new = prism(job), prism(transform(job, *MOTION))
        for ctrl in new['parents'][0]['controls']:
            ctrl[:] = [v*3 for v in ctrl]
        self.assertTrue(same_net(old, new))
        fields = ['1']*len(FIELDS)
        x = dict(body=old, initial=old, method=';'.join(fields))
        fields[FIELDS.index('accepted')] = '2'
        y = dict(body=new, initial=deepcopy(new), method=';'.join(fields))
        self.assertEqual(changes(x, y), ['accepted'])
        point = new['parents'][0]['controls'][-1]
        point[:] = [v*2 for v in point]
        self.assertEqual(changes(x, y), ['body', 'accepted'])
        y['initial']['interfaces'] = []
        self.assertEqual(changes(x, y), ['initial', 'body', 'accepted'])
        self.assertEqual(changes(x, {'refusal': 'miss'}), ['refusal'])

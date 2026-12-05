"""Fixed physical forcing on nested seven-block meshes."""
import argparse
import json
from itertools import product
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from cut_geometry import bounds, classify
from fitted import Solver, overlap
from heat_cache import H
from predecessor import measure, prepare, run, support
from regular import RegularMesh

ROOT = Path(__file__).resolve().parent
BULK = 800e6 / 1.5
MU = 320e6
ALPHA = 1.1e-4
EYE = np.eye(3)


class Reconstruction:
    """Pointwise antecedent of the predecessor's phase-overlap average."""

    def __init__(self, graph):
        self.phase, _, self.xyz, _, _ = graph
        self.axes = bounds(H)
        cell = self.cell(self.xyz)
        self.uid = np.full(tuple(len(a)-1 for a in self.axes)+(4,), -1)
        self.uid[(*cell, self.phase)] = np.arange(len(self.phase))
        self.neighbors = np.empty((len(self.phase), 16), int)
        self.gradient = np.empty((len(self.phase), 3, 16))
        self.groups = {}
        for phase in (1, 2, 3):
            members = np.flatnonzero(self.phase == phase)
            tree = cKDTree(self.xyz[members])
            self.groups[phase] = tree, members
            distance, index = tree.query(self.xyz[members], k=16)
            neighbors = members[index]
            self.neighbors[members] = neighbors
            offset = self.xyz[neighbors]-self.xyz[members, None]
            weight = 1/np.maximum(distance, .2)
            design = np.concatenate([np.ones((*distance.shape, 1)), offset], axis=-1)
            self.gradient[members] = np.linalg.pinv(design*weight[..., None])[:,1:]*weight[:,None]

    def cell(self, xyz):
        return tuple(np.searchsorted(a, x)-1 for a, x in zip(self.axes, xyz.T))

    def stencil(self, points):
        phase = classify(points)
        assert np.all(phase > 0)
        owner = self.uid[(*self.cell(points), phase)].copy()
        missing = owner < 0
        for value, (tree, members) in self.groups.items():
            use = missing & (phase == value)
            owner[use] = members[tree.query(points[use])[1]]
        neighbors = self.neighbors[owner]
        weights = np.einsum('pi,pij->pj', points-self.xyz[owner], self.gradient[owner])
        columns = np.column_stack((owner, neighbors))
        assert np.all(self.phase[columns] == phase[:,None])
        rows = np.repeat(np.arange(len(points)), columns.shape[1])
        entries = np.column_stack((np.ones(len(points)), weights))
        matrix = coo_matrix((entries.ravel(), (rows, columns.ravel())),
                            shape=(len(points), len(self.xyz))).tocsr()
        patch = np.column_stack((10+self.phase, self.xyz+self.phase[:,None]))
        expected = np.column_stack((10+phase, points+phase[:,None]))
        assert np.max(abs(matrix@patch-expected)) < 1e-9
        return matrix, float(np.mean(missing))


def rule(order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    index = np.array(list(product(range(order), repeat=3)))
    return (1+nodes[index])/2, weights[index].prod(axis=1)/8


class Equilibrium:
    def __init__(self, mesh, order):
        local, self.weights = rule(order)
        xyz, _, _ = mesh.quadrature(local)
        self.xyz = xyz.transpose(1,0,2)
        operators = [mesh.strain(point) for point in local]
        self.dev, self.trace, volume = map(np.stack, zip(*operators))
        self.volume = volume*self.weights[:,None]
        self.bulk_trace = BULK*self.trace*self.volume[...,None]
        self.bulk_matrix = np.einsum('qei,qej->eij', self.bulk_trace, self.trace)
        self.dev_matrix = self.dev.swapaxes(2,3)@self.dev
        self.dev_matrix *= 2*self.volume[...,None,None]
        self.mesh = mesh
        index = Solver(mesh)
        self.keep, self.scatter = index.keep, index.scatter
        self.row, self.col, self.size = index.row, index.col, index.size
        self.last_shear = None
        self.u = np.zeros(mesh.ndof)

    def step(self, history, shear, eigenstrain):
        loads = np.einsum('qe,qei->ei', eigenstrain, self.bulk_trace)
        loads -= np.einsum('qek,qeki,qe->ei', history, self.dev, self.volume)
        mesh = self.mesh
        rhs = np.bincount(mesh.dofs.ravel(), loads.ravel(), minlength=mesh.ndof)[mesh.free]
        if self.last_shear is None or not np.allclose(shear, self.last_shear, rtol=1e-13, atol=0):
            local = self.bulk_matrix+np.einsum('qe,qeij->eij', shear, self.dev_matrix)
            values = np.bincount(self.scatter, local.ravel()[self.keep])
            matrix = coo_matrix((values, (self.row,self.col)), shape=self.size).tocsc()
            self.factor = splu(matrix, permc_spec='MMD_AT_PLUS_A',
                               diag_pivot_thresh=0, options={'SymmetricMode': True})
            self.last_shear = shear
        self.u[mesh.free] = self.factor.solve(rhs)
        return self.u[mesh.dofs]


class Memory:
    def __init__(self, shape):
        self.sigma = np.zeros((*shape, 9))
        self.strain = np.zeros_like(self.sigma)
        self.previous_t = -150.

    def coefficients(self, t, dt):
        midpoint = (t+self.previous_t)/2
        eta = np.select([midpoint >= -100, midpoint >= -140],
                        [1.21e4, 4.2783e-23*np.exp(-.6091*midpoint)], 4.63e14)
        ratio = dt*MU/eta
        self.previous_t = t
        shear = MU*(-np.expm1(-ratio))/ratio
        return np.exp(-ratio)[...,None]*self.sigma-2*shear[...,None]*self.strain, shear

    def advance(self, strain, history, shear):
        self.strain = strain
        self.sigma = history+2*shear[...,None]*strain


def times_for(history, event):
    return np.r_[.30*np.arange(1,len(history)), event['time_s']]


def frozen(level, order, inputs, cloud_data, recon, cloud_matrix):
    graph, histories, events = inputs
    _, xyz, weight, retained = cloud_data
    mesh = RegularMesh(4*2**level)
    baseline_volume = Solver(mesh).volume
    projection, _ = overlap(mesh, graph, 20)
    reference_weights = (baseline_volume / baseline_volume.sum()) @ projection
    eq = Equilibrium(mesh, order)
    owner, gradients = mesh.locate(xyz)
    matrix, fallback = recon.stencil(eq.xyz.reshape(-1,3))
    masks = {'all': np.ones(len(xyz), bool), 'interior': retained}
    weights = {key: weight[mask]/weight[mask].sum() for key, mask in masks.items()}
    scores = {}
    reference_shift = {}
    for name, donor in histories.items():
        t_quad = (matrix@donor.T).T.reshape(len(donor), *eq.xyz.shape[:2])
        t_cloud = (cloud_matrix@donor.T).T
        times = times_for(donor, events[name])
        at_quad, at_cloud = Memory(eq.xyz.shape[:2]), Memory((len(xyz),))
        mean = donor @ reference_weights
        reference_shift[name] = float(abs(mean - t_cloud @ (weight / weight.sum())).max())
        traces = {key: [] for key in masks}
        previous = 0.
        for time, tq, tc, reference in zip(times, t_quad, t_cloud, mean, strict=True):
            history, shear = at_quad.coefficients(tq, time-previous)
            u = eq.step(history, shear, 3*ALPHA*(tq-reference))
            strain = np.einsum('qeki,ei->qek', eq.dev, u)
            at_quad.advance(strain, history, shear)

            history, shear = at_cloud.coefficients(tc, time-previous)
            du = u[owner].reshape(-1,8,3).transpose(0,2,1)@gradients
            dilation = np.trace(du, axis1=1, axis2=2)
            deviator = .5*(du+du.transpose(0,2,1))-dilation[:,None,None]*EYE/3
            at_cloud.advance(deviator.reshape(-1,9), history, shear)
            pressure = BULK*(dilation-3*ALPHA*(tc-reference))
            principal = np.linalg.eigvalsh(at_cloud.sigma.reshape(-1,3,3)+pressure[:,None,None]*EYE)
            for key, mask in masks.items():
                traces[key].append(measure(principal[mask], weights[key]))
            previous = time
        scores[name] = dict(times=times.tolist(),
                            **{key: np.stack(trace).tolist() for key,trace in traces.items()})
        print('fixed', level, order, name, flush=True)
    return dict(level=level, order=order, mode='fixed', scores=scores, fallback=fallback, reference_shift_k=reference_shift)


def aggregate(trace, times, cutoff):
    array = np.asarray(trace)[np.asarray(times) <= cutoff]
    peak = array[:,1].max()
    return np.array([array[:,0].max(), peak+20*np.log(np.exp((array[:,1]-peak)/20).sum())])


def gaps(row):
    out = {}
    for support_name in ('all', 'interior'):
        for window in (12, 100):
            values = {name: aggregate(data[support_name], data['times'], window)
                      for name, data in row['scores'].items()}
            strict = values['uniform_strict']
            graded = values['graded']
            tuned = values['uniform_released_policy']
            out[f'{support_name}_{window}'] = dict(
                paired=(graded-strict).tolist(), tuned_lead=(np.minimum(graded,strict)-tuned).tolist(),
                scores={name: value.tolist() for name,value in values.items()})
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('mode', choices=['fixed','baseline'])
    parser.add_argument('level', type=int, choices=[0,1])
    parser.add_argument('order', type=int)
    args = parser.parse_args()
    inputs = prepare()
    cloud = support()
    if args.mode == 'fixed':
        recon = Reconstruction(inputs[0])
        matrix, fallback = recon.stencil(cloud[1])
        row = frozen(args.level, args.order, inputs, cloud, recon, matrix)
        row['cloud_fallback'] = fallback
    else:
        from predecessor import make_sample
        row = run('regular', args.level, args.order, inputs, measure, make_sample, cloud)
        row.update(mode='baseline', order=args.order)
    row['gaps'] = gaps(row)
    print(row['gaps']['interior_100']['paired'], flush=True)
    path = ROOT/f'matched-{args.mode}-{args.level}-{args.order}.json'
    path.write_text(json.dumps(row, allow_nan=False)+'\n')


if __name__ == '__main__':
    main()

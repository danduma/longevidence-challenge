"""Recompute the scores from the cached temperatures and assert the archive."""
from hashlib import sha256

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree

from cut_geometry import bounds, classify
from fitted import Solver, overlap
from heat_cache import H
from predecessor import prepare
from predecessor_checks import differential, independent_cloud, independent_score
from regular import RegularMesh


def point_operator(graph, points):
    phase, _, xyz, _, _ = graph
    target_phase = classify(points)
    axes = bounds(H)

    def cells(x):
        return zip(*(np.digitize(v, edge, right=True)-1 for v, edge in zip(x.T, axes)))

    rows, cols, values = [], [], []
    miss = 0
    for p in (1,2,3):
        donor = np.flatnonzero(phase == p)
        target = np.flatnonzero(target_phase == p)
        coords = xyz[donor]
        tree = cKDTree(coords)
        lookup = dict(zip(cells(coords), range(len(coords)), strict=True))
        owner = np.array([lookup.get(cell, -1) for cell in cells(points[target])])
        fallback = owner < 0
        owner[fallback] = tree.query(points[target[fallback]])[1]
        miss += fallback.sum()
        unique, inverse = np.unique(owner, return_inverse=True)
        distance, nbr = tree.query(coords[unique], k=16)
        offset = coords[nbr]-coords[unique,None]
        scale = np.maximum(distance,.2)
        a = np.concatenate([np.ones_like(distance)[...,None], offset], axis=2)/scale[...,None]
        # Reduced QR solves all weighted regression right-hand sides.
        q, r = np.linalg.qr(a)
        fit = np.linalg.solve(r, q.swapaxes(1,2)/scale[:,None,:])[:,1:]
        correction = ((points[target]-coords[owner])[:,None,:]@fit[inverse])[:,0]
        cols.append(donor[np.column_stack([owner,nbr[inverse]])].ravel())
        rows.append(np.repeat(target,17))
        values.append(np.column_stack([np.ones(len(target)),correction]).ravel())
    matrix = coo_matrix((np.concatenate(values),(np.concatenate(rows),np.concatenate(cols))),
                        shape=(len(points),len(xyz))).tocsr()
    np.testing.assert_allclose(matrix@np.column_stack((11+phase,xyz)),
                               np.column_stack((11+target_phase,points)), atol=1e-9,rtol=0)
    return matrix, float(miss/len(points))


def check_overlap_antecedent(graph, histories):
    """Point reconstruction integrates back to the same center-phase average."""
    mesh = RegularMesh(4)
    indices = np.indices((4,)*3).reshape(3,-1).T
    points, _, weights = mesh.quadrature((indices+.5)/4)
    cell, node = np.where(classify(points) == mesh.label[:,None])
    operator, _ = point_operator(graph, points[cell,node])
    snapshot = np.column_stack([history[[0,39,70,-1]].T for history in histories.values()])
    values = operator@snapshot
    volume = np.bincount(cell,weights[cell,node])
    averaged = np.stack([np.bincount(cell,weights[cell,node]*v)/volume for v in values.T],axis=1)
    parent, _ = overlap(mesh,graph,4)
    np.testing.assert_allclose(averaged,parent@snapshot,rtol=0,atol=1e-9)


def tensors(gradient):
    dim = np.eye(3)
    # Reorder to tensor row, tensor column, node, displacement component.
    raw = np.einsum('...nj,ik->...ijnk', gradient, dim)
    strain = (raw+raw.swapaxes(-4,-3)).reshape(*gradient.shape[:-2],9,24)/2
    trace = strain[..., [0,4,8], :].sum(axis=-2)
    strain[..., [0,4,8], :] -= trace[...,None,:]/3
    return strain, trace


def relaxation(previous, current, step):
    midpoint = .5*(previous+current)
    eta = np.full_like(midpoint, 4.63e14)
    middle = (midpoint >= -140) & (midpoint < -100)
    eta[middle] = 4.2783e-23*np.exp(-.6091*midpoint[middle])
    eta[midpoint >= -100] = 1.21e4
    z = (320e6*step)/eta
    return np.exp(-z)[...,None], (640e6*(-np.expm1(-z))/z)[...,None]


def solve_fixed(level, order, inputs, cloud, cloud_operator, cloud_fallback, matched=False):
    graph, histories, events = inputs
    _, xyz, weights, interior = cloud
    mesh = RegularMesh(4*2**level)
    if matched:
        projection, _ = overlap(mesh, graph, 20)
        baseline_volume = Solver(mesh).volume
    points, gauss_weights = np.polynomial.legendre.leggauss(order)
    ijk = np.indices((order,)*3).reshape(3,-1).T
    local = (1+points[ijk])/2
    xq, jac, volume = mesh.quadrature(local)
    h = jac*mesh.width[:, None, None,:]
    qp = len(local)
    cells = len(mesh.cell)
    gradients = differential(np.tile(local,(cells,1)),h.reshape(-1,3,3)).reshape(cells,qp,8,3)
    b, div = tensors(gradients.swapaxes(0,1))
    vol = (volume*gauss_weights[ijk].prod(axis=1)/8).T
    bulk = 800e6/1.5
    kbulk = np.einsum('qei,qej,qe->eij',div,div,bulk*vol)
    dev_kernel = (b.swapaxes(-1,-2)@b)*vol[...,None,None]
    operator, fallback = point_operator(graph,xq.reshape(-1,3))
    owner, cloud_grad = mesh.locate(xyz, differential)
    bc, divc = tensors(cloud_grad)
    assert mesh.free.sum() == mesh.ndof-6
    reduced = np.cumsum(mesh.free)-1
    dof = reduced[mesh.dofs]
    valid = mesh.free[mesh.dofs]
    ii, jj = np.broadcast_arrays(dof[:,:,None], dof[:,None,:])
    keep = valid[:,:,None]&valid[:,None,:]
    n = mesh.free.sum()
    key, spread = np.unique((ii*n+jj)[keep],return_inverse=True)
    ii, jj = np.divmod(key,n)
    weight = weights/weights.sum()
    mask = {'all':slice(None),'interior':interior}
    scores = {}
    reference_shift = {}
    for name, donor in histories.items():
        time = np.r_[np.arange(1,len(donor))*.30, events[name]['time_s']]
        dt = np.diff(time,prepend=0.)
        tempq = (operator@donor.T).reshape(cells,qp,-1).transpose(2,1,0)
        tempc = (cloud_operator@donor.T).T
        references = (np.average(projection @ donor.T, axis=0, weights=baseline_volume)
                      if matched else tempc @ weight)
        reference_shift[name] = float(abs(references - tempc @ weight).max())
        t0q, t0c = -150., -150.
        epsq = sigq = np.zeros((qp,cells,9))
        epsc = sigc = np.zeros((len(xyz),9))
        u = np.zeros(mesh.ndof)
        tangent = None
        traces = {key: [] for key in mask}
        for tq, tc, step, reference in zip(tempq, tempc, dt, references, strict=True):
            beta_q = 3.3e-4*(tq-reference)
            relax, m = relaxation(t0q,tq,step)
            offset = relax*sigq-m*epsq
            if tangent is None or not np.allclose(m,tangent,rtol=1e-13,atol=0):
                cell_k = kbulk+np.einsum('qe,qeij->eij',m[...,0],dev_kernel)
                vals = np.bincount(spread,cell_k[keep])
                matrix = coo_matrix((vals,(ii,jj)),shape=(n,n)).tocsc()
                factor = splu(matrix,permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0,
                              options={'SymmetricMode': True})
                tangent = m
            load = np.sum((bulk*beta_q)[...,None]*div*vol[...,None],axis=0)
            load -= np.einsum('qeji,qej->qei',b,offset*vol[...,None]).sum(axis=0)
            rhs = np.bincount(mesh.dofs.ravel(),load.ravel(),minlength=mesh.ndof)
            u[mesh.free] = factor.solve(rhs[mesh.free])
            uc = u[mesh.dofs]
            epsq = (b@uc[None,...,None])[...,0]
            sigq = offset+m*epsq
            relax,m = relaxation(t0c,tc,step)
            new_epsc = (bc@uc[owner,:,None])[...,0]
            sigc = relax*sigc+m*(new_epsc-epsc)
            epsc = new_epsc
            pressure = bulk*(np.einsum('pi,pi->p',divc,uc[owner])-3.3e-4*(tc-reference))
            stress = sigc.copy()
            stress[:,[0,4,8]] += pressure[:,None]
            eigen = np.linalg.eigvalsh(stress.reshape(-1,3,3))
            for key, subset in mask.items():
                w = weights[subset]
                traces[key].append(independent_score(eigen[subset],w/w.sum()))
            t0q,t0c = tq,tc
        scores[name] = dict(times=time, **traces)
        print('verified fixed trajectory',level,order,name,flush=True)
    return dict(scores=scores, fallback=fallback, cloud_fallback=cloud_fallback, reference_shift_k=reference_shift)


def scores_from_trace(trace, time, horizon):
    selected = np.asarray(trace)[np.asarray(time) <= horizon]
    return np.array([selected[:,0].max(), 20*np.logaddexp.reduce(selected[:,1]/20)])


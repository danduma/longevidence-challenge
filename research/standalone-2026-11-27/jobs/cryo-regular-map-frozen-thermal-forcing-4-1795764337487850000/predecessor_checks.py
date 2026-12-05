"""Re-solve both maps and independently score pointwise principal stresses."""
from itertools import product

import numpy as np

from cut_geometry import CENTRE, POWERS, RADII
from regular import RegularMesh


def map_and_derivative(points):
    """Analytic Jacobian of the inherited spherical and radial maps."""
    sphere = np.empty_like(points)
    jac = np.empty((len(points), 3, 3))
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        a, b, c = points[:, [i, j, k]].T
        f = np.sqrt(1-(b*b+c*c)/2+b*b*c*c/3)
        sphere[:, i] = a*f
        jac[:, i, i] = f
        jac[:, i, j] = a*b*(-.5+c*c/3)/f
        jac[:, i, k] = a*c*(-.5+b*b/3)/f
    power = POWERS[1]
    l2_squared = np.sum(sphere**2, axis=1)
    lp_power = np.sum(abs(sphere)**power, axis=1)
    radial = np.sqrt(l2_squared)/lp_power**(1/power)
    dlog = (sphere/l2_squared[:, None]
            - np.sign(sphere)*abs(sphere)**(power-1)/lp_power[:, None])
    radial_jac = radial[:, None, None]*(np.eye(3)+sphere[:, :, None]*dlog[:, None])
    return CENTRE+sphere*radial[:, None]*RADII[1], RADII[1][:, None]*(radial_jac@jac)


def independent_cloud():
    fine = np.array([16,12,8])
    boxes = np.array(list(product(*(range(n) for n in fine))))
    combinations = np.array(list(product(range(3),repeat=3)))
    root = np.sqrt(3/5)
    nodes = np.array([-root,0,root])
    weights = np.array([5/9,8/9,5/9])
    reference = (-1+(2*boxes[:,None]+1+nodes[combinations])/fine).reshape(-1,3)
    xyz,jac = map_and_derivative(reference)
    weight = np.linalg.det(jac)*np.tile(weights[combinations].prod(axis=1),len(boxes))/fine.prod()
    singular = np.linalg.svd(jac,compute_uv=False)
    assert np.all(weight > 0)
    return reference,xyz,weight,singular[:,0] <= 10*singular[:,2]


def differential(local,jac):
    signs = np.array(list(product((-1,1),repeat=3)))
    def basis(points):
        return np.prod(.5+(points[:,None]-.5)*signs,axis=2)
    delta = 1e-5
    reference = np.stack([(basis(local+h)-basis(local-h))/(2*delta)
                          for h in np.eye(3)*delta],axis=1)
    return np.linalg.solve(jac.transpose(0,2,1),reference).transpose(0,2,1)


class IndependentSample:
    def __init__(self,mesh,data):
        ref,xyz,_,_ = data
        if isinstance(mesh,RegularMesh):
            self.owner,self.gradient = mesh.locate(xyz,differential)
        else:
            grid = (ref+1)*mesh.shape/2
            owner = np.floor(grid).astype(int)
            self.owner = np.ravel_multi_index(owner.T,mesh.shape)
            jac = map_and_derivative(ref)[1]
            self.gradient = differential(grid-owner,jac*mesh.width)

    def evaluate(self,u,history,shear,eigenstrain,bulk):
        i = self.owner
        du = np.einsum('pnk,pnj->pjk',self.gradient,u[i].reshape(-1,8,3))
        strain = .5*(du+du.transpose(0,2,1))
        trace = np.trace(strain,axis1=1,axis2=2)
        strain[:,range(3),range(3)] -= trace[:,None]/3
        sigma = 2*shear[i,None,None]*strain+history[i]
        sigma[:,range(3),range(3)] += bulk*(trace-eigenstrain[i])[:,None]
        return np.linalg.eigvalsh(sigma)


def independent_score(p,w):
    peak = p.max()
    return np.array([peak,peak+20_000*np.log(w@np.exp((p-peak)/20_000).sum(axis=1))])/1000



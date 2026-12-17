# SPDX-License-Identifier: Apache-2.0
"""Optional direct integration of a 3x3 rotation matrix and complex harmonics.

This calculation uses SciPy and NumPy. It has no role in certifying a root.
"""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial.transform import Rotation
from scipy.special import sph_harm_y

import attitude


def compare(order, near=False, steps=768, case=None, epsilon=0.):
    if case is None:
        case = attitude.setup(order,near)
    if case.order!=order:
        raise ValueError("inconsistent harmonic order")
    rates = np.array(case.inverse)
    internal = epsilon*np.array(case.normal)

    def rhs(_,state):
        mat = state.reshape((3,3))
        x,y,z = rates*(mat[2]-internal)
        skew = np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
        return (mat@skew).ravel()

    start = Rotation.from_rotvec([0,-np.arcsin(np.sqrt(case.C)),0]).as_matrix()
    end = case.period*case.periods
    sol = solve_ivp(rhs,[0,end],start.ravel(),method="DOP853",rtol=2e-13,atol=2e-14,
                    dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    times = np.linspace(0,end,case.periods*steps,endpoint=False)
    matrices = sol.sol(times).T.reshape((-1,3,3))
    normal = case.normal
    x_axis = np.cross(normal,[0,0,1])
    x_axis /= np.linalg.norm(x_axis)
    y_axis = np.cross(normal,x_axis)
    angles = np.linspace(0,2*np.pi,2*order+3,endpoint=False)
    ring = np.outer(np.cos(angles),x_axis)+np.outer(np.sin(angles),y_axis)
    points = (matrices@ring.T).transpose(0,2,1).reshape((-1,3))
    theta = np.arccos(points[:,2].clip(-1,1))
    phi = np.arctan2(points[:,1],points[:,0])
    basis = np.stack([sph_harm_y(ell,m,theta,phi)
                      for ell in range(order+1) for m in range(-ell,ell+1)])
    gram = (4*np.pi/len(points))*(basis@basis.T.conj())
    return dict(nodes=len(points),functions=len(gram),
                closure=float(abs(sol.y[:,-1]-start.ravel()).max()),
                max_error=float(abs(gram-np.eye(len(gram))).max()),
                next_error=float((points[:,2]**(2*order+2)).mean()-1/(2*order+3)))


if __name__=="__main__":
    for p,near in ((3,False),(4,False),(4,True)):
        results = compare(p,near)
        print("order",p,"near separatrix",near,results,flush=True)
        if not (results["closure"]<1e-8 and results["max_error"]<1e-8
                and abs(results["next_error"])>1e-5):
            raise ArithmeticError("unexpected residuals")

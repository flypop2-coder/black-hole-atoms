# SPDX-License-Identifier: Apache-2.0
"""黑洞原子的低温有效模型。无量纲能量、杂化态、稳定性和随机初值试验。
Python 3.12, NumPy >= 1.26, SciPy >= 1.11.  单独运行此文件即可复算。
This toy model is not a solution of the Einstein equations.
"""
from pathlib import Path
import argparse
import csv
import json

import numpy as np
from numpy.polynomial import Polynomial, Legendre
from scipy.optimize import minimize, brentq

HERE = Path(__file__).resolve().parent
BIAS = 1.2
MU = 0.01
TAU = 0.21
LABELS = ["S", "Px", "Py", "Pz", "Dz2", "Dx2-y2", "Dxy", "Dxz", "Dyz",
          "Fz3", "Fxz2", "Fyz2", "Fz(x2-y2)", "Fxyz", "Fx(x2-3y2)", "Fy(3x2-y2)"]
NAMES = ["", "单键", "直线", "平面正三角形", "正四面体", "三角双锥", "正八面体",
         "五角双锥", "四方反棱柱", "三帽三棱柱", "双帽四方反棱柱", "十一配位低对称构型", "正二十面体"]
TAGS = [str(i) for i in range(1, 13)] + ["4s"]
AXIS_COST = 0.5
SQUARE_TAU = 0.14  # Independent parameter in the fixed-axis example.


def levels(n, k):
    """待检验的响应分支。中心最高阶 k，其余为 0。"""
    return np.array([k] + [0] * n, int)


def params(tag):
    n = int(tag.rstrip("s"))
    if tag == "4s":
        return n, 2, AXIS_COST, SQUARE_TAU
    return n, int(n >= 2) + int(n >= 5) + int(n >= 10), 0., TAU


def response_cost(k, tau):
    return tau * np.sum(k * (k + 1)) / 2


def fg(q, mu, levels_, chi=0., bias=None):
    """返回 U/E* 和解析梯度，省去与位置无关的开启能。允许复步微分。
    q 为相对第 0 个黑洞的 3N 个坐标，已消去整体平移。第 i 个邻居质量为 mu*M。
    所有黑洞两两耦合。只有 0 号的固定 z 轴可选用附加各向异性 chi。
    """
    if bias is None:
        bias = BIAS
    x = np.vstack((np.zeros(3), q.reshape(-1, 3)))
    y = x[None, :, :] - x[:, None, :]
    eye = np.eye(len(x))
    w = (1 - eye) / np.sqrt((y * y).sum(2) + eye)
    n = y * w[:, :, None]
    u = mu * w
    u[0] = w[0]
    u[:, 0] = w[:, 0]
    c = n @ n.transpose(0, 2, 1)
    k = levels_[:, None, None]
    h = (bias + c) / (bias + 1)
    K = h ** (2 * k)
    J = 2 * k / (bias + 1) * h ** (2 * k - 1)
    ii = np.arange(len(x))
    K[:, ii, ii] = 1
    J[:, ii, ii] = 0
    z = n[0, :, 2]
    ku = (K @ u[:, :, None])[:, :, 0]
    energy = -u.sum() / 2 + (u * ku).sum() / 4 + chi * np.sum((u[0] * z)**2) / 2
    rad = u * w * (1 - ku) / 2
    ang = ((u[:, :, None] * J * u[:, None, :]) @ n) / 2
    rad[0] -= chi * w[0] * u[0]**2 * z**2
    ang[0, :, 2] += chi * u[0]**2 * z
    grad = rad[:, :, None] * n + w[:, :, None] * (
        ang - n * np.sum(n * ang, axis=2)[:, :, None])
    return energy, (grad.sum(0) - grad.sum(1))[1:].ravel()


def ring(k, z=0., phi=0.):
    a = 2 * np.pi * np.arange(k) / k + phi
    return np.array([np.sqrt(1-z*z)*np.cos(a), np.sqrt(1-z*z)*np.sin(a), np.full(k, z)]).T


def seed(tag):
    poles = np.array([[0., 0., 1.], [0., 0., -1.]])
    if tag == "1":
        return poles[:1]
    if tag == "2":
        return poles
    if tag == "3":
        return ring(3)
    if tag == "4":
        return np.vstack([poles[:1], ring(3, -1/3)])
    if tag == "4s":
        return ring(4)
    if tag in ("5", "6", "7"):
        return np.vstack([poles, ring(int(tag)-2)])
    if tag == "8":
        return np.vstack([ring(4, .57), ring(4, -.57, np.pi/4)])
    if tag == "9":
        return np.vstack([ring(3, .70), ring(3, -.70), ring(3, 0, np.pi/3)])
    if tag == "10":
        return np.vstack([poles, ring(4, .42), ring(4, -.42, np.pi/4)])
    if tag == "11":
        # A rounded, unrestrained random-start minimum used as a reproducible seed.
        return np.array([[.0144,1.4176,-.9688],[1.2289,-1.0587,.4135],[-1.6188,0,-.3266],
                         [-.6435,-1.4484,.5557],[-1.0583,0,1.4029],[1.3047,0,-1.0093],
                         [.6334,0,1.5908],[.0144,-1.4176,-.9688],[1.2289,1.0587,.4135],
                         [-.6052,0,-1.6393],[-.6435,1.4484,.5557]])
    if tag == "12":
        return np.vstack([poles, ring(5, 1/np.sqrt(5)), ring(5, -1/np.sqrt(5), np.pi/5)])
    raise ValueError(tag)


def best_scale(q, args):
    """U(lambda q) = -A/lambda + B/lambda**2. Optimize over positive lambda."""
    f1 = fg(q, *args)[0]
    f2 = fg(2*q, *args)[0]
    a, b = f1 - 4*f2, 2*f1 - 4*f2
    assert a > 0 and b > 0
    return 2*b/a


def hessian(q, args, finite=False):
    eye = np.eye(len(q))
    if finite:
        d = 2e-5
        rows = [(fg(q+d*e, *args)[1] - fg(q-d*e, *args)[1])/(2*d) for e in eye]
    else:
        rows = [fg(q+1e-22j*e, *args)[1].imag/1e-22 for e in eye]
    H = np.array(rows)
    return (H+H.T)/2


def complement(q, chi):
    axes = np.eye(3)[-1:] if chi else np.eye(3)
    T = np.array([np.cross(a, q.reshape(-1, 3)).ravel() for a in axes]).T
    U, s, _ = np.linalg.svd(T, full_matrices=True)
    return U[:, (s > 1e-8).sum():]


def spectrum(q, args, finite=False):
    W = complement(q, args[2])
    H = hessian(q, args, finite)
    vals, modes = np.linalg.eigh(W.T @ H @ W)
    return vals, W @ modes


def stationary(tag, args):
    """Refine a stationary point of the desired symmetry, including unstable ones."""
    q = seed(tag).ravel()
    q *= best_scale(q, args)
    for _ in range(22):
        g = fg(q, *args)[1]
        if np.linalg.norm(g) < 3.e-13:
            return q
        w = complement(q, args[2])
        H = w.T @ hessian(q, args) @ w
        d = w @ np.linalg.lstsq(H, -w.T @ g, rcond=1e-11)[0]
        q += d * min(1, .5/np.linalg.norm(d))
    raise ArithmeticError((tag, args, np.linalg.norm(fg(q,*args)[1])))


def angular(n, k):
    """Real harmonics y_l normalized by y_l(n).y_l(m)=P_l(n.m)."""
    x, y, z = n.T
    out = [np.ones((len(n), 1))]
    if k >= 1:
        out.append(n)
    if k >= 2:
        out.append(np.column_stack([(3*z*z-1)/2, np.sqrt(3)/2*(x*x-y*y),
                                   np.sqrt(3)*x*y, np.sqrt(3)*x*z, np.sqrt(3)*y*z]))
    if k >= 3:
        out.append(np.column_stack([z*(5*z*z-3)/2,
                                   np.sqrt(3/8)*x*(5*z*z-1), np.sqrt(3/8)*y*(5*z*z-1),
                                   np.sqrt(15)/2*z*(x*x-y*y), np.sqrt(15)*x*y*z,
                                   np.sqrt(5/8)*x*(x*x-3*y*y), np.sqrt(5/8)*y*(3*x*x-y*y)]))
    assert k <= 3
    return out


def vectors(n, k):
    poly = (Polynomial([BIAS/(BIAS+1), 1/(BIAS+1)])**k).convert(kind=Legendre)
    v = np.hstack([np.sqrt(a)*col for a, col in zip(poly.coef, angular(n, k))])
    h = ((BIAS+n@n.T)/(BIAS+1))**k
    assert np.max(abs(v@v.T-h)) < 1.e-12
    return v


def hybrids(q, k):
    x = q.reshape(-1, 3)
    n = x / np.linalg.norm(x, axis=1)[:, None]
    V = vectors(n, k)
    ranks = [np.linalg.matrix_rank(V[:, :(j+1)**2], tol=1e-9) for j in range(k+1)]
    v, U = np.linalg.eigh(V@V.T)
    if ranks[-1] < len(n):
        return None, ranks
    H = (U / np.sqrt(v)) @ U.T @ V
    assert np.max(np.abs(H @ H.T - np.eye(len(n)))) < 1e-11
    if k == 1:
        assert np.max(np.abs(H - np.column_stack(
            [np.full(len(n), 1/np.sqrt(len(n))), n*np.sqrt((len(n)-1)/len(n))]))) < 1.e-10
    return H, ranks


def matrix_energy(q, mu, levels_, chi):
    """Direct second implementation via response matrices, independent of fg."""
    pos = np.vstack([np.zeros(3), q.reshape(-1, 3)])
    e = 0.
    for i, center in enumerate(pos):
        keep = np.arange(len(pos)) != i
        y = pos[keep] - center
        r = np.linalg.norm(y, axis=1)
        n = y / r[:, None]
        u = np.where((np.arange(len(pos))[keep] == 0) | (i == 0), 1., mu)/r
        v = vectors(n, levels_[i])
        X = (v.T*u)@v
        e += np.trace(X@X - 2*X)/4
        if i == 0:
            e += chi * np.sum((u*n[:, 2])**2)/2
    return e


def signature(q):
    x = q.reshape(-1, 3)
    r = np.linalg.norm(x, axis=1)
    n = x/r[:, None]
    ij = np.triu_indices(len(x), 1)
    cos = (n@n.T)[ij]
    d = np.linalg.norm(x[:, None] - x[None, :], axis=2)[ij]
    return np.r_[np.sort(r), np.sort(cos), np.sort(d)]


def model_checks():
    rng = np.random.default_rng(535)
    errs = []
    for N in [2, 4, 7, 9, 12]:
        q = rng.normal(size=3*N)
        lv = rng.integers(0, 4, size=N+1)
        args = (.34, lv, .28)
        value, grad = fg(q, *args)
        a = abs(value - matrix_energy(q, *args))
        explicit = np.array([fg(q + 1e-22j*t, *args)[0].imag/1e-22 for t in np.eye(len(q))])
        b = np.max(abs(explicit - grad))
        errs.append((a, b))
    checks = np.max(errs, axis=0)
    assert max(checks) < 2.e-10
    return checks


def random_test(q, args, repeats, seed_):
    """Unconstrained BFGS, no angular symmetry imposed. Counts are not probabilities."""
    rng = np.random.default_rng(seed_)
    ref = signature(q)
    cnt = dict(match=0, close_pair=0, escaped=0, other=0)
    N = len(q)//3
    for _ in range(repeats):
        x = rng.normal(size=(N, 3))
        initial = x/np.linalg.norm(x, axis=1)[:, None]*rng.uniform(1.2, 2.3, (N, 1))
        res = minimize(fg, initial.ravel(), args=args, jac=True, method="BFGS",
                       options={"gtol":2e-9, "maxiter":350})
        x = res.x.reshape(-1, 3)
        d = np.linalg.norm(x[:, None] - x[None, :], axis=2)
        np.fill_diagonal(d, np.inf)
        deviation = max(abs(signature(res.x)-ref))
        if deviation < 5.e-5 and np.linalg.norm(res.jac) < 1.e-6:
            cnt["match"] += 1
        elif d.min() < .1:
            cnt["close_pair"] += 1
        elif np.max(np.linalg.norm(x, axis=1)) > 10:
            cnt["escaped"] += 1
        else:
            cnt["other"] += 1
    return cnt


def write_csv(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def branch_test(q, args, tau):
    """固定形状，允许各阶独立优化整体大小，同时检验固定位置的逐个黑洞换阶。
    19 阶的代价至少 26.6 E*，通用下界对 tau=.14 的四配位、.21 的十二配位均足够。
    """
    mu, lv, chi = args
    n, k = len(lv)-1, lv[0]
    assert tau*19*20/2 > n*(n+1)/4  # each pair contributes at least -0.5
    costs = np.arange(19)*np.arange(1,20)/2
    fixed = fg(q, *args)[0] + response_cost(lv, tau)
    marginal = np.inf
    for i in range(n+1):
        for j in range(19):
            if j == lv[i]:
                continue
            changed = lv.copy()
            changed[i] = j
            diff = fg(q, mu, changed, chi)[0] + response_cost(changed, tau) - fixed
            marginal = min(marginal, diff)
    assert marginal > 0
    e = []
    for j in range(19):
        a = (mu, levels(n,j), chi)
        e.append(fg(q*best_scale(q,a),*a)[0])
    e = np.array(e)
    assert np.argmin(e + tau*costs) == k
    lo = max([0.] + [(e[k]-e[j])/(costs[j]-costs[k]) for j in range(k+1,19)])
    hi = min([np.inf] + [(e[j]-e[k])/(costs[k]-costs[j]) for j in range(k)])
    return e, lo, hi, marginal


def check_square():
    info = []
    for k in (1, 2):
        lv = levels(4,k)
        a = (MU,lv,0.)
        x = stationary("4s",a)
        H, ranks = hybrids(x,k)
        r = np.linalg.norm(x[:3])
        lam0 = spectrum(x,a)[0][0]
        # z_i proportional to (+1,-1,+1,-1) bends the square.
        e = np.zeros((4,3))
        e[:,2] = np.array([1,-1,1,-1])/2
        bend = e.ravel()
        assert abs(bend @ hessian(x,a) @ bend - lam0) < 1e-10
        critical = -lam0 * r**4
        for chi in [0.,critical-.01,critical,critical+.01,.5]:
            b = (MU,lv,chi)
            assert np.linalg.norm(fg(x,*b)[1]) < 1.e-11
            bend_curvature = bend @ hessian(x,b) @ bend
            assert abs(bend_curvature-(lam0+chi/r**4)) < 1.e-10
            info.append(dict(k=k,rank=ranks[-1],chi=chi,critical_chi=critical,
                             bend=bend_curvature,minimum=spectrum(x,b)[0][0]))
    return info


def check_mass_ratio():
    """五配位的两条稳定分支在何处交换能量顺序。"""
    def point(mu,k):
        lv = levels(5,k)
        args = (mu,lv,0.)
        q = stationary("5",args)
        return fg(q,*args)[0]+response_cost(lv,TAU), spectrum(q,args)[0][0]
    cross = brentq(lambda mu:point(mu,1)[0]-point(mu,2)[0],.02,.25)
    out = []
    for mu in sorted([.01,.05,.10,cross,.15,.20,.25,1.]):
        e1,v1 = point(mu,1)
        e2,v2 = point(mu,2)
        out.append(dict(mu=mu,k1_energy=e1,k2_energy=e2,k1_curvature=v1,k2_curvature=v2))
    return out


def main(repeats):
    check = model_checks()
    summary, comparisons, coeffs, spectra, randoms, layouts = [], [], [], [], [], {}
    lower, upper = 0., np.inf
    for tag in TAGS:
        n, k, chi, tau = params(tag)
        lv = levels(n,k)
        args = (MU,lv,chi)
        q = stationary(tag,args)
        val, grad = fg(q,*args)
        total = val + response_cost(lv,tau)
        eig, vec = spectrum(q,args)
        assert eig[0] > 1e-5 and np.linalg.norm(grad) < 1e-10
        assert abs(matrix_energy(q,*args)-val) < 1.e-11
        finite_error = np.max(np.abs(spectrum(q,args,True)[0]-eig))
        assert finite_error < 1.e-7
        H, ranks = hybrids(q,k)
        assert H is not None
        orth_error = np.max(np.abs(H@H.T-np.eye(n)))
        e, low, high, defect = branch_test(q,args,tau)
        if tag != "4s":
            lower, upper = max(low,lower), min(high,upper)
        x = q.reshape(-1,3)
        r = np.linalg.norm(x,axis=1)
        direction = x / r[:,None]
        angles = np.degrees(np.arccos(np.clip((direction@direction.T)[np.triu_indices(n,1)],-1,1)))
        name = NAMES[n] if tag != "4s" else "平面正方形"
        ranks_added = np.diff([0]+ranks).tolist()
        summary.append(dict(tag=tag,geometry=name,N=n,mu=MU,k=k,tau=tau,chi=chi,
                            ranks_added="+".join(map(str,ranks_added)),r_min=min(r),r_max=max(r),
                            energy=total,curvature_min=eig[0],num_modes=len(eig),
                            residual=np.linalg.norm(grad),H_orth_error=orth_error,
                            spectrum_diff=finite_error,level_flip_gap=defect,
                            angles_deg=" ".join(map(str,np.unique(np.round(angles,5))))))
        comparisons.append(dict(tag=tag,tau=tau,lo_tau=low,hi_tau=high,preferred_k=k,
                           **{f"bare_k{j}":ev for j,ev in enumerate(e)}))
        for i, row in enumerate(H):
            coeffs.append(dict(tag=tag,neighbor=i+1,x=x[i,0],y=x[i,1],z=x[i,2],
                          **{a:t for a,t in zip(LABELS,np.pad(row,(0,16-len(row))))}))
        for i, ev in enumerate(eig):
            spectra.append(dict(tag=tag,mode=i+1,curvature=ev))
        if n > 1 and repeats:
            cnt = random_test(q,args,repeats,56129+(60 if chi else n))
            randoms.append(dict(tag=tag,repeats=repeats,**cnt))
        layouts[tag] = dict(name=name,positions=np.round(x,10).tolist(),H=np.round(H,10).tolist(),
                            k=k,tau=tau,chi=chi,minCurvature=round(eig[0],9),ranks=ranks_added,
                            angles=np.unique(np.round(angles,2)).tolist())
        print(tag, name, "k =", k, "E =", round(total,7), "min =", round(eig[0],8), flush=True)
    assert lower < TAU < upper
    write_csv("stability.csv",summary)
    write_csv("levels.csv",comparisons)
    write_csv("hybrids.csv",coeffs)
    write_csv("spectrum.csv",spectra)
    write_csv("square.csv",check_square())
    write_csv("mass_ratio.csv",check_mass_ratio())
    if repeats:
        write_csv("random_starts.csv", randoms)
    (HERE / "states.json").write_text(json.dumps(layouts,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print("Common tau interval:", lower,upper)
    print("Energy / gradient errors:", check)
    print("Maximum Hessian eigenvalue difference:", max(row["spectrum_diff"] for row in summary))
    print("Maximum orthogonality residual:", max(row["H_orth_error"] for row in summary))
    print("Maximum force residual:", max(row["residual"] for row in summary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=48, help="随机初态数，0 则跳过该项且不改动原表。")
    parser.add_argument("--reference", action="store_true", help="重算初始 b=2 对照组，输出到 reference-b2 子目录。")
    options = parser.parse_args()
    if options.repeats < 0:
        parser.error("--repeats must be non-negative")
    if options.reference:
        BIAS = 2.
        SQUARE_TAU = .15
        HERE = HERE / "reference-b2"
        HERE.mkdir(exist_ok=True)
    main(options.repeats)

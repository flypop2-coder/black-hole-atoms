"""检验文中的局部四键模型。运行 python3 verify_sp3.py，仅依赖 NumPy。"""
from itertools import combinations, product
from math import atan, cos, degrees, sin, sqrt

import numpy as np

PAIRS = tuple(combinations(range(4), 2))
ALPHA = atan(1 / sqrt(2))
RNG = np.random.default_rng(20261216)


def unit(x):
    return x / np.linalg.norm(x, axis=-1, keepdims=True)


def two_pairs(angle):
    c, s = cos(angle), sin(angle)
    return np.array([[c, 0, s], [-c, 0, s], [0, c, -s], [0, -c, -s]])


def response(n, f):
    return np.concatenate([np.full((*n.shape[:-1], 1), sqrt(f)),
                           sqrt(1 - f) * n], axis=-1)


def star_spectrum(n, f=0.25, eta=1.0):
    """中心四态 + 近邻各取朝内的一态，成键强度 t=1。"""
    v = response(n, f)
    v[:, 3] *= eta
    h = np.zeros((8, 8))
    h[:4, 4:] = -v.T
    h[4:, :4] = -v
    return np.linalg.eigvalsh(h)


def bonding(n, f=0.25):
    return star_spectrum(n, f)[:4].sum()


def gravity(n):
    """只计近邻相互引力，单位 Gm²/R。中心项在固定半径下为常量。"""
    return -sum(1 / np.linalg.norm(n[i] - n[j]) for i, j in PAIRS)


def angular_hessian(n, energy, step=0.0002):
    """每个方向允许两种独立的切向位移，包含整体转动。"""
    u = unit(np.cross(n, np.roll(n, 1, axis=1)))
    v = np.cross(n, u)

    def shifted(offset):
        return energy(unit(n + u * offset[::2, None] + v * offset[1::2, None]))

    axes = step * np.eye(8)
    return np.array([[(shifted(a + b) + shifted(-a - b)
                       - shifted(a - b) - shifted(-a + b)) / (4 * step**2)
                      for a in axes] for b in axes])


def local_tests():
    tet, sq = two_pairs(ALPHA), two_pairs(0)
    dots = np.array([tet[i] @ tet[j] for i, j in PAIRS])
    np.testing.assert_allclose(dots, -1 / 3)
    np.testing.assert_allclose(response(tet, .25) @ response(tet, .25).T, np.eye(4), atol=1e-14)
    np.testing.assert_allclose([bonding(tet), bonding(sq)], [-4, -1 - sqrt(6)])
    np.testing.assert_allclose([star_spectrum(tet)[0], star_spectrum(sq)[0]], [-1, -sqrt(1.5)])
    np.testing.assert_allclose([gravity(tet), gravity(sq)], [-3 * sqrt(1.5), -1 - 2 * sqrt(2)])
    print(f"键角 {degrees(np.arccos(dots[0])):.6f}°，与参考平面夹角 {degrees(ALPHA):.6f}°")
    for name, n in [("正四面体", tet), ("平面正方形", sq)]:
        print(f"{name}  四态占用 {bonding(n):.8f} t，单粒子最低能 {star_spectrum(n)[0]:.8f} t，"
              f"外层引力能 {gravity(n):.8f} Gm²/R")
    # 连续改变 f、方向与轴向耦合比，交叉核对解析式和本征值。
    for a, f, eta in RNG.uniform([0, 0, 0], [np.pi / 2, 1, 2], (250, 3)):
        e = star_spectrum(two_pairs(a), f, eta)[:4].sum()
        exact = -2 * (sqrt(f) + sqrt(1 - f) * (sqrt(2) * cos(a) + eta * sin(a)))
        np.testing.assert_allclose(e, exact, atol=1e-12)
    # 四个方向独立随机选取，未预置分组或对称轴。
    n = unit(RNG.normal(size=(10000, 4, 3)))
    for f in (0, .1, .25, .5, .88, 1):
        v = response(n, f)
        energy = -np.linalg.svd(v, compute_uv=False).sum(axis=1)
        lower = -2 * (sqrt(f) + sqrt(3 * (1 - f)))
        assert energy.min() >= lower - 1e-11
        np.testing.assert_allclose(bonding(tet, f), lower, atol=1e-11)
    g = -sum(1 / np.linalg.norm(n[:, i] - n[:, j], axis=1) for i, j in PAIRS)
    assert g.max() <= gravity(tet) + 1e-12
    print("10 000 组自由方向、6 个 s 权重、250 组轴向耦合参数通过。")


def stability_tests():
    tet = two_pairs(ALPHA)
    for step in (0.0004, 0.0002, 0.0001):
        a = angular_hessian(tet, bonding, step)
        b = angular_hessian(tet, gravity, step)
        eig, basis = np.linalg.eigh(a)
        diagonal = [0] * 3 + [-7 * sqrt(6) / 16] * 3 + [-9 * sqrt(6) / 32] * 2
        np.testing.assert_allclose(eig, [0] * 3 + [.5] * 3 + [.75] * 2, atol=2e-6)
        np.testing.assert_allclose(basis.T @ b @ basis, np.diag(diagonal), atol=2e-6)
        for sign, count in [(-1, 3), (1, 0)]:
            full = b + (7 * sqrt(6) / 8 + sign / 100) * a
            assert np.count_nonzero(np.linalg.eigvalsh(full) < -1e-5) == count
    print(f"五个非平凡角向模式，二次稳定要求 t/(Gm²/R) > {7 * sqrt(6) / 8:.8f}。")


def diamond_network():
    """2×2×2 个常规晶胞。坐标单位为晶格常数的 1/4，周期边界。"""
    cell = np.array([[0, 0, 0], [0, 2, 2], [2, 0, 2], [2, 2, 0]])
    cell = np.vstack((cell, cell + 1))
    pos = np.vstack([cell + np.array(b) for b in product((0, 4), repeat=3)])
    count = len(pos)
    edges = []
    for i, j in combinations(range(count), 2):
        d = (pos[j] - pos[i] + 4) % 8 - 4
        if d @ d == 3:
            edges.append((i, j, d))
    assert count == 64 and len(edges) == 2 * count
    degree = np.zeros(count, dtype=int)
    for i, j, _ in edges:
        degree[i] += 1
        degree[j] += 1
    assert np.all(degree == 4)

    def hamiltonian(shifts, f):
        h = np.zeros((4 * count, 4 * count))
        for i, j, d in edges:
            n = unit(d + shifts[j] - shifts[i])
            hop = -np.outer(response(n, f), response(-n, f))
            a, b = slice(4 * i, 4 * i + 4), slice(4 * j, 4 * j + 4)
            h[a, b], h[b, a] = hop, hop.T
        return h

    zero = np.zeros_like(pos)
    mat = hamiltonian(zero, .25)
    np.testing.assert_allclose(mat @ mat, np.eye(4 * count), atol=1e-13)
    np.testing.assert_allclose(np.linalg.eigvalsh(mat), np.repeat([-1, 1], 2 * count))
    for distort, f in [(RNG.normal(0, 0.12, pos.shape), .25), (zero, .35)]:
        h = hamiltonian(distort, f)
        assert np.linalg.eigvalsh(h)[:2 * count].sum() > -2 * count + 1e-8
    print(f"周期金刚石网络 {count} 个原子、{len(edges)} 条键，"
          f"半填充能量 {-2 * count} t，形变或偏离理想混合均使该项升高。")


if __name__ == "__main__":
    local_tests()
    stability_tests()
    diamond_network()

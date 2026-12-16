"""Plane frame stiffness solver with member end releases and second-order (P-Δ and P-δ)
analysis by geometric stiffness iteration.

Units: inch, kip. Global axes: x to the right, y up, rotation counterclockwise.
Member local axis runs from node i to node j. Distributed load w (kip/in) acts in global -y
(gravity) on any member and is converted to local components.

Member end forces are reported in local coordinates as [N_i, V_i, M_i, N_j, V_j, M_j] acting
ON the member. Axial force N is reported as tension positive via `axial()`.
"""
from __future__ import annotations

import math

import numpy as np

from .common import DesignError


class Frame:
    def __init__(self):
        self.nodes: list[tuple[float, float]] = []
        self.supports: dict[int, tuple[bool, bool, bool]] = {}
        self.members: list[dict] = []

    def node(self, x, y, tol=1e-6):
        for k, (a, b) in enumerate(self.nodes):
            if abs(a - x) < tol and abs(b - y) < tol:
                return k
        self.nodes.append((float(x), float(y)))
        return len(self.nodes) - 1

    def support(self, n, rx=True, ry=True, rz=False):
        self.supports[n] = (rx, ry, rz)

    def member(self, i, j, E, A, I, rel_i=False, rel_j=False, nseg=1, tag=None):
        """Add a member, subdivided into nseg elements. Returns the list of element ids."""
        xi, yi = self.nodes[i]
        xj, yj = self.nodes[j]
        ids, prev = [], i
        for k in range(1, nseg + 1):
            nxt = j if k == nseg else self.node(xi + (xj - xi) * k / nseg, yi + (yj - yi) * k / nseg)
            self.members.append({"i": prev, "j": nxt, "E": E, "A": A, "I": I,
                                 "rel_i": rel_i and k == 1, "rel_j": rel_j and k == nseg, "tag": tag})
            ids.append(len(self.members) - 1)
            prev = nxt
        return ids

    # ------------------------------------------------------------------ element
    def _geom(self, e):
        m = self.members[e]
        (xi, yi), (xj, yj) = self.nodes[m["i"]], self.nodes[m["j"]]
        L = math.hypot(xj - xi, yj - yi)
        c, s = (xj - xi) / L, (yj - yi) / L
        T = np.zeros((6, 6))
        T[0, 0] = T[1, 1] = T[3, 3] = T[4, 4] = c
        T[0, 1] = T[3, 4] = s
        T[1, 0] = T[4, 3] = -s
        T[2, 2] = T[5, 5] = 1.0
        return L, c, s, T

    @staticmethod
    def _klocal(E, A, I, L, N):
        a, b = E * A / L, E * I / L ** 3
        k = np.array([
            [a, 0, 0, -a, 0, 0],
            [0, 12 * b, 6 * b * L, 0, -12 * b, 6 * b * L],
            [0, 6 * b * L, 4 * b * L * L, 0, -6 * b * L, 2 * b * L * L],
            [-a, 0, 0, a, 0, 0],
            [0, -12 * b, -6 * b * L, 0, 12 * b, -6 * b * L],
            [0, 6 * b * L, 2 * b * L * L, 0, -6 * b * L, 4 * b * L * L]])
        if N:
            g = N / L
            kg = g * np.array([
                [0, 0, 0, 0, 0, 0],
                [0, 6 / 5, L / 10, 0, -6 / 5, L / 10],
                [0, L / 10, 2 * L * L / 15, 0, -L / 10, -L * L / 30],
                [0, 0, 0, 0, 0, 0],
                [0, -6 / 5, -L / 10, 0, 6 / 5, -L / 10],
                [0, L / 10, -L * L / 30, 0, -L / 10, 2 * L * L / 15]])
            k = k + kg
        return k

    def _element(self, e, N, w, stiff):
        """Condensed local stiffness and fixed-end force vector (forces on member from load)."""
        m = self.members[e]
        L, c, s, T = self._geom(e)
        f = stiff.get(e, 1.0) if isinstance(stiff, dict) else stiff
        k = self._klocal(m["E"] * f, m["A"], m["I"], L, N)     # reduce E only (0.8τb EI, 0.8 EA)
        # gravity load w (kip/in, global -y) → local components per unit length
        wx, wy = -w * s, -w * c                      # local axial, local transverse
        fef = np.array([-wx * L / 2, -wy * L / 2, -wy * L * L / 12, -wx * L / 2, -wy * L / 2, wy * L * L / 12])
        # fef = end forces the supports exert on a fixed-fixed member, negated to "equivalent" form below
        rel = [d for d, r in ((2, m["rel_i"]), (5, m["rel_j"])) if r]
        if rel:
            keep = [d for d in range(6) if d not in rel]
            kbb = k[np.ix_(rel, rel)]
            kab = k[np.ix_(keep, rel)]
            kinv = np.linalg.inv(kbb)
            kc = np.zeros((6, 6))
            kc[np.ix_(keep, keep)] = k[np.ix_(keep, keep)] - kab @ kinv @ kab.T
            fc = np.zeros(6)
            fc[keep] = fef[keep] - kab @ kinv @ fef[rel]
            k, fef = kc, fc
        return k, fef, T, L

    # ------------------------------------------------------------------ solve
    def solve(self, nodal: dict, wload: dict, second_order=True, stiff=1.0, max_iter=40, tol=1e-7):
        """nodal: {node: (Fx, Fy, Mz)}; wload: {element: w (kip/in, down)}.

        Returns dict with displacements U (n×3), element end forces (local, on member),
        reactions and the iteration count.
        """
        nn = len(self.nodes)
        ndof = 3 * nn
        F = np.zeros(ndof)
        for n, (fx, fy, mz) in nodal.items():
            F[3 * n: 3 * n + 3] += (fx, fy, mz)
        fixed = []
        for n, r in self.supports.items():
            fixed += [3 * n + d for d in range(3) if r[d]]
        free = np.array(sorted(set(range(ndof)) - set(fixed)))
        N = np.zeros(len(self.members))
        U = np.zeros(ndof)
        it = 0
        for it in range(1, max_iter + 1):
            K = np.zeros((ndof, ndof))
            Fe = F.copy()
            parts = []
            for e, m in enumerate(self.members):
                k, fef, T, L = self._element(e, N[e] if second_order else 0.0, wload.get(e, 0.0), stiff)
                kg = T.T @ k @ T
                dofs = [3 * m["i"], 3 * m["i"] + 1, 3 * m["i"] + 2, 3 * m["j"], 3 * m["j"] + 1, 3 * m["j"] + 2]
                K[np.ix_(dofs, dofs)] += kg
                Fe[dofs] -= T.T @ fef
                parts.append((k, fef, T, dofs))
            # nodes whose rotation has no stiffness (all members pinned there): tiny spring
            diag = np.abs(np.diag(K))
            scale = diag.max() if diag.size else 1.0
            for n in range(nn):
                d = 3 * n + 2
                if diag[d] < 1e-9 * scale and d in set(free):
                    K[d, d] += 1e-6 * scale
            Kff = K[np.ix_(free, free)]
            try:
                c = np.linalg.cholesky(Kff)
                Uf = np.linalg.solve(c.T, np.linalg.solve(c, Fe[free]))
            except np.linalg.LinAlgError:
                raise DesignError("The frame is unstable under this load combination (stiffness matrix is "
                                  "not positive definite: check supports, releases and second-order effects).")
            Unew = np.zeros(ndof)
            Unew[free] = Uf
            forces = []
            Nn = np.zeros(len(self.members))
            for e, (k, fef, T, dofs) in enumerate(parts):
                f = k @ (T @ Unew[dofs]) + fef
                forces.append(f)
                Nn[e] = f[3]                         # tension positive (force on j end along +x local)
            conv = np.max(np.abs(Unew - U)) <= tol * max(1.0, np.max(np.abs(Unew)))
            U = Unew
            if not second_order or (conv and it > 1):
                break
            N = Nn
        else:
            raise DesignError("Second-order analysis did not converge: the frame is near its buckling load.")
        R = K @ U - Fe
        return {"U": U.reshape(nn, 3), "forces": forces, "reactions": {n: R[3 * n: 3 * n + 3] for n in self.supports},
                "iterations": it}

    def local_moments(self, e, f, w, npts=5):
        """Moment (sagging positive, i.e. tension on the local -y side) along element e."""
        L, c, s, T = self._geom(e)
        wy = -w * c
        xs = np.linspace(0, L, npts)
        # f[1] = V_i (local +y on member), f[2] = M_i (ccw on member)
        M = -f[2] + f[1] * xs + wy * xs ** 2 / 2
        return xs, M

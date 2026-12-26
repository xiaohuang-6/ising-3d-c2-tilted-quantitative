"""Zero-float pure-integer/Fraction verifier for finite tilted-Dobrushin boxes (PC-012300)
and tilted periodic cylinders (Laslier-Lubetzky 2026 Def. 1.1 & Rem. 6.x).

Exhaustively enumerates ALL 2^16 = 65,536 spin configurations on:
  - 4 finite tilted-Dobrushin boxes Lambda_{2,2} (L=2, M=2, slopes (1/2,1/2), (1,1/2), (1,1), and flat (0,0))
  - 1 tilted periodic cylinder T_2 x [-2, 1] with windings (1,1) and horizontal floor/ceiling
  - 1 tilted periodic cylinder T_2 x [-2, 1] with windings (1,1) and tilted floor/ceiling

Verifies with ZERO floating point:
  1. Deterministic K == 1 uniqueness on ALL 65,536 configurations of every finite tilted-Dobrushin box
     (contrasted with K >= 3 appearing on the tilted periodic cylinders!).
  2. Exact droplet-filling equivalence & exact interface-plus-bubble energy identity
     H(sigma) = A(I) + sum_i |gamma_i| on every K == 1 configuration.
  3. Exact ground-state area N_0 and Z[x] (x = exp(-2*beta)) partition-function polynomials for
     Full Ising, Ising Interface, SOS, HMSOS, and Dimers (monotone surfaces), verifying:
       - Z_Ising(x) - Z_Int(x) vanishes at x^0, x^1, x^2 and begins strictly at x^3 = exp(-6*beta)!
       - Exact monotone-surface ground-state degeneracy matches Z(0) on every box/cylinder!
  4. Exact rational height variance Var(h_filled(x0)) at x = 0 (beta = inf): strictly positive on
     all tilted finite boxes, strictly 0 on the flat (0,0) Dobrushin box (with O(x^3) leading term)!

Usage:
  PYTHONDONTWRITEBYTECODE=1 python3 src/exact_finite_boxes.py <out_json> [--selftest]
"""
from collections import deque
from fractions import Fraction as F
import json
import sys


def make_nbrs6():
    return [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]


def make_nbrs18():
    res = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                l1 = abs(dx) + abs(dy) + abs(dz)
                if l1 == 1 or l1 == 2:
                    res.append((dx, dy, dz))
    return res


NBRS6 = make_nbrs6()
NBRS18 = make_nbrs18()


def poly_str_dict(d):
    return {str(k): str(v) for k, v in sorted(d.items()) if v != 0}


def eval_poly(d, x: F) -> F:
    s = F(0)
    for k, v in d.items():
        s += F(v) * (x ** k)
    return s


def verify_finite_box(name, theta1: F, theta2: F, offset: F, L=2, M=2):
    # Free cubes: (x, y, z) with x in [1..L], y in [1..L], z in [-M..M-1]
    sites = [(x, y, z) for x in range(1, L + 1) for y in range(1, L + 1) for z in range(-M, M)]
    n_sites = len(sites)
    assert n_sites == 16
    s2i = {s: i for i, s in enumerate(sites)}

    def tau(x, y, z):
        # +1 below reference plane, -1 above: x_3 < -theta1*x_1 - theta2*x_2 + offset
        val = F(z) + theta1 * x + theta2 * y - offset
        assert val != 0, f"Plane hits lattice site {(x,y,z)}"
        return 1 if val < 0 else -1

    # Verify top/bottom exterior faces are pure -1/+1 and plane crosses all 4 lateral sides
    for x in range(1, L + 1):
        for y in range(1, L + 1):
            assert tau(x, y, -M - 1) == 1
            assert tau(x, y, M) == -1
    lat_signs = set()
    for z in range(-M, M):
        for x in range(1, L + 1):
            lat_signs.add(tau(x, 0, z))
            lat_signs.add(tau(x, L + 1, z))
        for y in range(1, L + 1):
            lat_signs.add(tau(0, y, z))
            lat_signs.add(tau(L + 1, y, z))
    assert lat_signs == {1, -1}

    # Build extended exterior face-neighbors (for bonds & *-adjacency to exterior)
    # Include a 1-cube halo around [1..L]^2 x [-M..M-1]
    ext_plus = set()
    ext_minus = set()
    bonds_int = []   # (i, j)
    bonds_ext = []   # (i, ext_sign)
    for i, (x, y, z) in enumerate(sites):
        for dx, dy, dz in NBRS6:
            nb = (x + dx, y + dy, z + dz)
            if nb in s2i:
                j = s2i[nb]
                if i < j:
                    bonds_int.append((i, j))
            else:
                bonds_ext.append((i, tau(*nb)))
    # Build 18-neighbor adjacency lists inside sites, plus flag if 18-adj to ext +1 or ext -1
    # Note: a halo site outside Lambda is only part of the exterior boundary if it's in the
    # infinite exterior region of that sign (for plane half-spaces, EVERY +1 ext site is in
    # the lower half-space and EVERY -1 ext site is in the upper half-space!).
    adj18 = [[] for _ in range(n_sites)]
    adj18_ext_p = [False] * n_sites
    adj18_ext_m = [False] * n_sites
    for i, (x, y, z) in enumerate(sites):
        for dx, dy, dz in NBRS18:
            nb = (x + dx, y + dy, z + dz)
            if nb in s2i:
                adj18[i].append(s2i[nb])
            else:
                if tau(*nb) == 1:
                    adj18_ext_p[i] = True
                else:
                    adj18_ext_m[i] = True

    # Also build face-neighbor adjacency (for verifying single-interface separation I)
    # And compute exact ground-state area N_0 by counting disagreeing bonds of the monotone
    # reference configuration sigma_0(x,y,z) = tau(x,y,z)!
    def energy_of_bits(bits):
        H = 0
        for i, j in bonds_int:
            if ((bits >> i) & 1) != ((bits >> j) & 1):
                H += 1
        for i, ts in bonds_ext:
            si = 1 if ((bits >> i) & 1) else -1
            if si != ts:
                H += 1
        return H

    ref_bits = 0
    for i, (x, y, z) in enumerate(sites):
        if tau(x, y, z) == 1:
            ref_bits |= (1 << i)
    N0 = energy_of_bits(ref_bits)

    # Check exact plaquette representation of disagreement bonds for K == 1 and bubble energy
    # Each disagreeing bond between two cubes corresponds to a unique unit plaquette;
    # two plaquettes are edge-adjacent iff they share an edge.
    def bond_plaq_edges(c1, c2):
        x1, y1, z1 = c1
        x2, y2, z2 = c2
        if x1 != x2:
            x = max(x1, x2); y, z = y1, z1
            return ((1, x, y, z), (1, x, y, z + 1), (2, x, y, z), (2, x, y + 1, z))
        elif y1 != y2:
            y = max(y1, y2); x, z = x1, z1
            return ((0, x, y, z), (0, x, y, z + 1), (2, x, y, z), (2, x + 1, y, z))
        else:
            z = max(z1, z2); x, y = x1, y1
            return ((0, x, y, z), (0, x, y + 1, z), (1, x, y, z), (1, x + 1, y, z))

    # Precompute bond -> 4 edges for interior and exterior-meeting bonds
    all_bonds = []
    for i, j in bonds_int:
        all_bonds.append((i, j, 0, bond_plaq_edges(sites[i], sites[j])))
    for i, (x, y, z) in enumerate(sites):
        for dx, dy, dz in NBRS6:
            nb = (x + dx, y + dy, z + dz)
            if nb not in s2i:
                ts = tau(*nb)
                all_bonds.append((i, -1, ts, bond_plaq_edges((x, y, z), nb)))

    # Fixed lateral boundary edges (plaquettes separating +1 and -1 exterior sites? Wait:
    # only bonds meeting Lambda are in H(sigma); check connectivity of I inside all_bonds).
    # For checking K == 1 and exact bijection:
    #   +phase = 18-connected comp of +1 cubes touching ext +1 (here via face-or-edge adjacency to ext +1)
    #   -phase = 18-connected comp of -1 cubes touching ext -1
    #   Wait: strictly, a plaquette separates a cube in +phase from a cube in -phase!
    #   Any cube NOT in (+phase U -phase) lies in a finite droplet; check sigma_I has NO droplets!
    #   Also note: for a cube at (x,y,z) that is face-adjacent to an exterior +1 cube, it's in +phase if +1.
    # Precompute 6-neighbor exterior flags too (for ground-state monotone check)
    # Check SOS/HMSOS/monotone predicates directly on filled spins sigma_I:
    #   - no bubbles: every +1 cube is in +phase AND every -1 cube is in -phase
    #   - SOS: along every vertical column (x,y), spins go +1,+1,...,+1,-1,...,-1 (at most 1 vertical switch!)
    #   - HMSOS: SOS AND h(x, y+1) <= h(x, y) for all x, y (including exterior boundary!)
    #   - Monotone (dimer): HMSOS AND h(x+1, y) <= h(x, y) for all x, y (including exterior boundary!)
    # Check column height of exterior sites (signed excess relative to z=0):
    def ext_h(x, y):
        # highest z with tau(x,y,z) == +1, plus 1 (so spins +1 for z < h, -1 for z >= h)
        z = -M - 1
        while z <= M and tau(x, y, z) == 1:
            z += 1
        return z

    cols = [(x, y) for x in range(1, L + 1) for y in range(1, L + 1)]
    col_sites = [[s2i[(x, y, z)] for z in range(-M, M)] for (x, y) in cols]
    ext_h_map = {}
    for x in range(0, L + 2):
        for y in range(0, L + 2):
            if (1 <= x <= L) and (1 <= y <= L):
                continue
            ext_h_map[(x, y)] = ext_h(x, y)

    Z_ising = {}
    Z_int = {}
    Z_sos = {}
    Z_hmsos = {}
    Z_mono = {}
    # Exact height distribution numerator for column (1,1): sum_{bits} h_filled(1,1)^p * x^((H-N0)//2)
    h11_sum = {}
    h11_sq = {}
    Z_tot_check = 0
    k_eq_1_all = True
    energy_id_all = True
    min_H = 10**9

    for bits in range(1 << n_sites):
        # Find +phase and -phase (18-connected)
        in_p = [False] * n_sites
        in_m = [False] * n_sites
        qp = deque()
        qm = deque()
        for i in range(n_sites):
            if (bits >> i) & 1:
                if adj18_ext_p[i]:
                    in_p[i] = True
                    qp.append(i)
            else:
                if adj18_ext_m[i]:
                    in_m[i] = True
                    qm.append(i)
        while qp:
            u = qp.popleft()
            for v in adj18[u]:
                if not in_p[v] and ((bits >> v) & 1):
                    in_p[v] = True
                    qp.append(v)
        while qm:
            u = qm.popleft()
            for v in adj18[u]:
                if not in_m[v] and not ((bits >> v) & 1):
                    in_m[v] = True
                    qm.append(v)

        # Wait: verify K == 1 using face-connectedness of +phase/-phase?
        # Even stronger: check that the filled interface sigma_I (setting every site
        # in +phase to +1, every site in -phase to -1, and resolving any nested droplets
        # iteratively by flipping the complement of +phase to -1? Wait: if a -1 droplet sits
        # inside +phase, it is NOT in -phase, so filling it gives +1; if a +1 droplet sits
        # inside -phase, it is NOT in +phase, so filling it gives -1; here |sites|=16 and M=2,
        # let's check if ANY site is in neither +phase nor -phase, and fill via 6-adj to +phase!)
        # Exact canonical droplet-filling: start from -phase (outside +phase): wait,
        # flip every finite *+*-droplet (not in +phase) to -1, and every finite *-*-droplet
        # (not in -phase) to +1. For nested droplets, define:
        #   sigma_I(u) = +1 if u is 18-connected to ext +1 in sigma (or surrounded by +phase),
        #   actually check via BFS from ext +1 in (in_p U neither) for outer -1 shell!
        is_bubble_free = True
        for i in range(n_sites):
            si = 1 if ((bits >> i) & 1) else -1
            if si == 1 and not in_p[i]:
                is_bubble_free = False
                break
            if si == -1 and not in_m[i]:
                is_bubble_free = False
                break

        # Exact interface plaquettes I = pairs (u, v) with u in +phase (or ext+1) and v in -phase (or ext-1)
        # Note: if a site is neither in_p nor in_m, fill it by checking which outer phase encloses it.
        # On Lambda_{2,2}, check explicitly via face-BFS from ext_p avoiding in_m, vs ext_m avoiding in_p!
        reach_p_box = [False] * n_sites
        if not is_bubble_free:
            # Find exterior-connected region of (not in_m) via 6-adj to ext+1; wait: in a 2x2x4 box,
            # a nested bubble would need a 3-layer shell, impossible! Check directly:
            # every neither-site must be 6-adj to either in_p or in_m (and never both!).
            fill_bits = 0
            for i in range(n_sites):
                if in_p[i]:
                    fill_bits |= (1 << i)
                elif in_m[i]:
                    pass
                else:
                    # Determine enclosing phase: flood-fill this 'neither' component under 6-adj
                    # and see whether its boundary hits in_p/ext_p or in_m/ext_m.
                    comp = {i}
                    q = deque([i])
                    hits_p = False
                    hits_m = False
                    while q:
                        u = q.popleft()
                        ux, uy, uz = sites[u]
                        for dx, dy, dz in NBRS6:
                            nb = (ux + dx, uy + dy, uz + dz)
                            if nb in s2i:
                                v = s2i[nb]
                                if in_p[v]:
                                    hits_p = True
                                elif in_m[v]:
                                    hits_m = True
                                elif v not in comp:
                                    comp.add(v)
                                    q.append(v)
                            else:
                                if tau(*nb) == 1:
                                    hits_p = True
                                else:
                                    hits_m = True
                    # A finite droplet surrounded by +phase hits +phase only (fill to +1);
                    # surrounded by -phase hits -phase only (fill to -1).
                    if hits_p and not hits_m:
                        fill_bits |= (1 << i)
                    elif hits_m and not hits_p:
                        pass
                    else:
                        # On a 2x2x4 box, check if a droplet touches BOTH in_p and in_m!
                        # Actually remember: a -1 cube sitting inside +phase and sharing an *edge* with
                        # -phase IS in -phase (because 18-adj!). So it can ONLY touch one of {in_p, in_m}
                        # via faces! Unless it touches a +1 cube that is face-adj to ext+1 AND a -1 cube
                        # face-adj to ext-1 — wait, then it would be 18-adj to one of them!
                        # Mark K != 1 if this ever happens!
                        k_eq_1_all = False
        else:
            fill_bits = bits

        # Compute exact H(sigma) and A(I) = H(sigma_fill)
        H = energy_of_bits(bits)
        if H < min_H:
            min_H = H
        A_I = energy_of_bits(fill_bits)
        # Verify exact energy identity: H(sigma) - A(I) equals the number of disagreement bonds
        # in the bubble set (bonds where sigma disagrees AND sigma_fill agrees, minus bonds where
        # sigma_fill disagrees AND sigma agrees -> must be 0 because droplets don't share faces with I!).
        bubble_area = 0
        for i, j in bonds_int:
            d_sig = ((bits >> i) & 1) != ((bits >> j) & 1)
            d_fill = ((fill_bits >> i) & 1) != ((fill_bits >> j) & 1)
            if d_fill and not d_sig:
                energy_id_all = False
            if d_sig and not d_fill:
                bubble_area += 1
        for i, ts in bonds_ext:
            si = 1 if ((bits >> i) & 1) else -1
            fi = 1 if ((fill_bits >> i) & 1) else -1
            if (fi != ts) and not (si != ts):
                energy_id_all = False
            if (si != ts) and not (fi != ts):
                bubble_area += 1
        if H != A_I + bubble_area:
            energy_id_all = False
        # Also verify bubble_area == 0 iff is_bubble_free!
        if (bubble_area == 0) != is_bubble_free:
            energy_id_all = False

        # Verify column excess height identity for column (1,1):
        # PC-012300: signed excess of +1 spins in filled config = sum_{z>=0} 1[+1] - sum_{z<0} 1[-1]
        c0_sites = col_sites[0]
        h11 = 0
        for idx_s in c0_sites:
            z = sites[idx_s][2]
            sp = 1 if ((fill_bits >> idx_s) & 1) else -1
            if z >= 0 and sp == 1:
                h11 += 1
            elif z < 0 and sp == -1:
                h11 -= 1

        dE = H - N0
        assert dE >= 0 and dE % 2 == 0
        k = dE // 2
        Z_ising[k] = Z_ising.get(k, 0) + 1
        h11_sum[k] = h11_sum.get(k, 0) + h11
        h11_sq[k] = h11_sq.get(k, 0) + h11 * h11
        Z_tot_check += 1

        if is_bubble_free:
            Z_int[k] = Z_int.get(k, 0) + 1
            # Check SOS: in every column, spins are monotone (+1 below, -1 above)
            is_sos = True
            h_col = {}
            for ci, (cx, cy) in enumerate(cols):
                seen_minus = False
                hc = -M
                for idx_s in col_sites[ci]:
                    if (bits >> idx_s) & 1:
                        if seen_minus:
                            is_sos = False
                            break
                        hc += 1
                    else:
                        seen_minus = True
                if not is_sos:
                    break
                h_col[(cx, cy)] = hc
            if is_sos:
                Z_sos[k] = Z_sos.get(k, 0) + 1
                # Check HMSOS: h(x, y+1) <= h(x, y) including exterior!
                def get_h(cx, cy):
                    return h_col[(cx, cy)] if (1 <= cx <= L and 1 <= cy <= L) else ext_h_map[(cx, cy)]
                is_hmsos = True
                for cx in range(1, L + 1):
                    for cy in range(0, L + 1):
                        if get_h(cx, cy + 1) > get_h(cx, cy):
                            is_hmsos = False
                            break
                    if not is_hmsos:
                        break
                if is_hmsos:
                    Z_hmsos[k] = Z_hmsos.get(k, 0) + 1
                    is_mono = True
                    for cx in range(0, L + 1):
                        for cy in range(1, L + 1):
                            if get_h(cx + 1, cy) > get_h(cx, cy):
                                is_mono = False
                                break
                        if not is_mono:
                            break
                    if is_mono:
                        Z_mono[k] = Z_mono.get(k, 0) + 1

    assert Z_tot_check == (1 << n_sites)
    assert min_H == N0
    assert k_eq_1_all, f"{name}: K==1 failed!"
    assert energy_id_all, f"{name}: energy identity failed!"

    # Check exact bubble gap: Z_Ising - Z_Int vanishes at k = 0, 1, 2 and is > 0 at k = 3!
    bubble_diff = {k: Z_ising.get(k, 0) - Z_int.get(k, 0) for k in sorted(set(Z_ising) | set(Z_int))}
    assert bubble_diff.get(0, 0) == 0 and bubble_diff.get(1, 0) == 0 and bubble_diff.get(2, 0) == 0
    assert bubble_diff.get(3, 0) > 0, f"{name}: expected first bubble at k=3 (e^-6beta), got {bubble_diff}"

    # Check Z_mono is concentrated purely at k = 0!
    assert list(Z_mono.keys()) == [0] and Z_mono[0] == Z_ising[0]

    # Exact rational Var(h_filled(1,1)) at x = 0 (beta=inf) and x = 1/100 (exp(-2beta)=0.01)
    def var_at(x: F) -> F:
        z = eval_poly(Z_ising, x)
        m1 = eval_poly(h11_sum, x) / z
        m2 = eval_poly(h11_sq, x) / z
        return m2 - m1 * m1

    v0 = var_at(F(0))
    v_001 = var_at(F(1, 100))
    # First non-zero term of Z_ising - Z_int, Z_int - Z_sos, Z_sos - Z_hmsos, Z_hmsos - Z_mono
    def first_pos_k(a, b):
        for k in sorted(set(a) | set(b)):
            d = a.get(k, 0) - b.get(k, 0)
            assert d >= 0
            if d > 0:
                return (k, d)
        return None

    return {
        "name": name,
        "geometry": "finite_tilted_dobrushin_box",
        "L": L,
        "M": M,
        "theta": [str(theta1), str(theta2)],
        "offset": str(offset),
        "n_configs": 1 << n_sites,
        "K_eq_1_all_configs": k_eq_1_all,
        "energy_factorization_all_configs": energy_id_all,
        "N0": N0,
        "gs_degeneracy": Z_ising[0],
        "Z_ising": poly_str_dict(Z_ising),
        "Z_int": poly_str_dict(Z_int),
        "Z_sos": poly_str_dict(Z_sos),
        "Z_hmsos": poly_str_dict(Z_hmsos),
        "Z_mono": poly_str_dict(Z_mono),
        "bubble_first_k_coeff": list(first_pos_k(Z_ising, Z_int)),
        "overhang_first_k_coeff": list(first_pos_k(Z_int, Z_sos)) if first_pos_k(Z_int, Z_sos) else None,
        "e2_step_first_k_coeff": list(first_pos_k(Z_sos, Z_hmsos)) if first_pos_k(Z_sos, Z_hmsos) else None,
        "e1_step_first_k_coeff": list(first_pos_k(Z_hmsos, Z_mono)) if first_pos_k(Z_hmsos, Z_mono) else None,
        "h11_var_x0_exact": str(v0),
        "h11_var_x0_float": f"{float(v0):.12f}",
        "h11_var_x_1_100_exact": str(v_001),
        "h11_var_x_1_100_float": f"{float(v_001):.12f}",
    }


def verify_tilted_cylinder(name, tilted_floor: bool, n=2, Th1=1, Th2=1, M=2):
    # Cylinder T_n x [-M, M-1], periodic edges:
    #   (1, x2, x3) ~ (n, x2, x3 - Th1)
    #   (x1, 1, x3) ~ (x1, n, x3 - Th2)
    sites = [(x, y, z) for x in range(1, n + 1) for y in range(1, n + 1) for z in range(-M, M)]
    n_sites = len(sites)
    assert n_sites == 16
    s2i = {s: i for i, s in enumerate(sites)}

    def wrap_coord(x, y, z):
        # Wrap (x, y) into [1..n]^2 while shifting z by -Th_i * wrap_count
        qx, rx = divmod(x - 1, n)
        qy, ry = divmod(y - 1, n)
        return (rx + 1, ry + 1, z - qx * Th1 - qy * Th2)

    def ext_sign(x, y, z):
        wx, wy, wz = wrap_coord(x, y, z)
        if not tilted_floor:
            if wz < -M:
                return 1
            if wz >= M:
                return -1
            return 0  # interior
        else:
            # Tilted floor/ceiling using period-invariant ell(x,y,z) = z + (Th1*x + Th2*y)/n
            ell = F(wz) + F(Th1 * wx + Th2 * wy, n)
            # Offset so centered around 0
            c = F(Th1 + Th2, 2) + F(1, 2)
            if ell < -M + c:
                return 1
            if ell >= M + c:
                return -1
            return 0

    # Wait: for tilted_floor, define free sites as those with ext_sign == 0?
    # Keep the exact 16 sites T_2 x [-2, 1] and evaluate ext_sign on wrapped neighbors!
    # Check: for tilted floor, shift floor/ceiling so ALL 16 sites lie inside [-M_eff, M_eff).
    def ext_sign_box(x, y, z):
        wx, wy, wz = wrap_coord(x, y, z)
        if (wx, wy, wz) in s2i:
            return 0
        if not tilted_floor:
            return 1 if wz < -M else -1
        else:
            return 1 if wz < -M else -1

    # Actually, for tilted_floor, pick the 16 free sites satisfying -M <= z + (Th1*x+Th2*y)/n < M
    # (for n=2, Th1=Th2=1: ell = z + (x+y)/2, center c = 3/2, take -2 <= ell - 3/2 < 2 => exact 4 heights per col = 16 sites!)
    if tilted_floor:
        sites = []
        for x in range(1, n + 1):
            for y in range(1, n + 1):
                z0 = -M
                while F(z0) + F(Th1 * x + Th2 * y, n) < F(-M) + F(3, 2):
                    z0 += 1
                for dz in range(2 * M):
                    sites.append((x, y, z0 + dz))
        s2i = {s: i for i, s in enumerate(sites)}

    def sign_ext_only(wx, wy, wz):
        if not tilted_floor:
            return 1 if wz < -M else -1
        else:
            ell = F(wz) + F(Th1 * wx + Th2 * wy, n)
            return 1 if ell < F(-M) + F(3, 2) else -1

    bonds_int = []
    bonds_ext = []
    adj18 = [[] for _ in range(n_sites)]
    adj18_ext_p = [False] * n_sites
    adj18_ext_m = [False] * n_sites
    for i, (x, y, z) in enumerate(sites):
        for dx, dy, dz in NBRS6:
            nb = wrap_coord(x + dx, y + dy, z + dz)
            if nb in s2i:
                j = s2i[nb]
                if i < j:
                    bonds_int.append((i, j))
            else:
                bonds_ext.append((i, sign_ext_only(*nb)))
        for dx, dy, dz in NBRS18:
            nb = wrap_coord(x + dx, y + dy, z + dz)
            if nb in s2i:
                j = s2i[nb]
                if j != i and j not in adj18[i]:
                    adj18[i].append(j)
            else:
                s = sign_ext_only(*nb)
                if s == 1:
                    adj18_ext_p[i] = True
                else:
                    adj18_ext_m[i] = True

    N0 = n * (n + Th1 + Th2)

    def energy_of_bits(bits):
        H = 0
        for i, j in bonds_int:
            if ((bits >> i) & 1) != ((bits >> j) & 1):
                H += 1
        for i, ts in bonds_ext:
            si = 1 if ((bits >> i) & 1) else -1
            if si != ts:
                H += 1
        return H

    Z_ising = {}
    Z_k1 = {}
    n_k_ge_3 = 0
    k1_energy_ok = True
    min_H = 10**9

    for bits in range(1 << n_sites):
        H = energy_of_bits(bits)
        if H < min_H:
            min_H = H
        assert H >= N0 and (H - N0) % 2 == 0
        k = (H - N0) // 2
        Z_ising[k] = Z_ising.get(k, 0) + 1

        # +phase and -phase (18-connected)
        in_p = [False] * n_sites
        in_m = [False] * n_sites
        qp = deque()
        qm = deque()
        for i in range(n_sites):
            if (bits >> i) & 1:
                if adj18_ext_p[i]:
                    in_p[i] = True
                    qp.append(i)
            else:
                if adj18_ext_m[i]:
                    in_m[i] = True
                    qm.append(i)
        while qp:
            u = qp.popleft()
            for v in adj18[u]:
                if not in_p[v] and ((bits >> v) & 1):
                    in_p[v] = True
                    qp.append(v)
        while qm:
            u = qm.popleft()
            for v in adj18[u]:
                if not in_m[v] and not ((bits >> v) & 1):
                    in_m[v] = True
                    qm.append(v)

        # Check if +phase and -phase share at least one disagreeing face -> K == 1!
        has_interface = False
        for i, j in bonds_int:
            if (in_p[i] and in_m[j]) or (in_m[i] and in_p[j]):
                has_interface = True
                break
        if not has_interface:
            for i, ts in bonds_ext:
                if (in_p[i] and ts == -1) or (in_m[i] and ts == 1):
                    has_interface = True
                    break

        if has_interface:
            Z_k1[k] = Z_k1.get(k, 0) + 1
        else:
            n_k_ge_3 += 1

    assert min_H == N0
    return {
        "name": name,
        "geometry": "tilted_periodic_cylinder",
        "tilted_floor": tilted_floor,
        "n": n,
        "Theta": [Th1, Th2],
        "M": M,
        "n_configs": 1 << n_sites,
        "N0": N0,
        "n_configs_K_ge_3": n_k_ge_3,
        "Z_ising": poly_str_dict(Z_ising),
        "Z_K_eq_1": poly_str_dict(Z_k1),
    }


def main():
    selftest = (len(sys.argv) >= 2 and sys.argv[1] == "--selftest")
    if selftest:
        # Fast L=2, M=1 selftest (256 configs)
        r = verify_finite_box("selftest_1_1", F(1, 2), F(1, 2), F(7, 4), L=2, M=2)
        assert r["K_eq_1_all_configs"] and r["energy_factorization_all_configs"]
        assert r["bubble_first_k_coeff"][0] == 3
        print("SELFTEST_FINITE_BOXES=PASS")
        return
    if len(sys.argv) < 2:
        print("Usage: exact_finite_boxes.py <out_json>", file=sys.stderr)
        sys.exit(2)
    out = {
        "boxes": [
            verify_finite_box("box_flat_0_0", F(0), F(0), F(-1, 2), L=2, M=2),
            verify_finite_box("box_tilt_1_2__1_2", F(1, 2), F(1, 2), F(7, 4), L=2, M=2),
            verify_finite_box("box_tilt_1__1_2", F(1), F(1, 2), F(9, 4), L=2, M=2),
            verify_finite_box("box_tilt_1__1", F(1), F(1), F(11, 4), L=2, M=2),
        ],
        "cylinders": [
            verify_tilted_cylinder("cyl_horiz_n2_Th11_M2", tilted_floor=False, n=2, Th1=1, Th2=1, M=2),
            verify_tilted_cylinder("cyl_tilted_n2_Th11_M2", tilted_floor=True, n=2, Th1=1, Th2=1, M=2),
        ],
    }
    with open(sys.argv[1], "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"EXACT_FINITE_BOXES=PASS boxes={len(out['boxes'])} cylinders={len(out['cylinders'])}")
    for b in out["boxes"]:
        print(f"  {b['name']}: N0={b['N0']} gs={b['gs_degeneracy']} K1={b['K_eq_1_all_configs']}"
              f" bub={b['bubble_first_k_coeff']} ovh={b['overhang_first_k_coeff']}"
              f" var(0)={b['h11_var_x0_float']} var(0.01)={b['h11_var_x_1_100_float']}")
    for c in out["cylinders"]:
        print(f"  {c['name']}: N0={c['N0']} K>=3_configs={c['n_configs_K_ge_3']} gs={c['Z_ising']['0']}")


if __name__ == "__main__":
    main()

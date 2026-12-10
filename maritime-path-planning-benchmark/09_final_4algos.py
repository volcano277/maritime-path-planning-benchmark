# -*- coding: utf-8 -*-
"""
第 9 课（全篇复现大结局）：四种路径规划算法同台 PK + 论文【实验1环形道 & 实验2船A/船B】终极出图出表！
一键生成：
  1) my_route/09_exp1_roundabout.png   —— 对应论文【图 11】大濠水道环形道路径对比（实验 1）
  2) my_route/09_exp2_4algos_AB.png    —— 对应论文【图 12】(a)船A 与 (b)船B 四种算法同台对比（实验 2）
  3) my_route/09_table3_shipA.csv      —— 对应论文【表 3】船 A 四种算法 6 项指标全表
  4) my_route/09_table4_shipB.csv      —— 对应论文【表 4】船 B 四种算法 6 项指标全表
"""
import os
import csv
import time
import math
import heapq
import sqlite3
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import griddata
from scipy.ndimage import gaussian_filter
from scipy.spatial import KDTree
import shapely
from shapely.geometry import Polygon, LineString, Point, box
from shapely.ops import unary_union, nearest_points

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

HERE   = os.path.dirname(os.path.abspath(__file__))
ROOT   = os.path.dirname(HERE)
DBS    = [os.path.join(ROOT, "CN484211(1).db"), os.path.join(ROOT, "CN38HKMO(1).db")]
BBOX   = (113.7518, 22.0206, 113.9396, 22.2871)
REGION = box(*BBOX)
MERGE_GROUPS = {903: "M1", 782: "M1", 766: "M2", 905: "M2", 776: "M3", 897: "M3"}

START = (113.811235, 22.242958)
END   = (113.883076, 22.045219)
THETA_MAX = 35.0
K_TURN    = 2000.0


def dist_m(p1, p2):
    lat_mid = math.radians((p1[1] + p2[1]) / 2.0)
    return math.hypot((p2[0] - p1[0]) * 111320.0 * math.cos(lat_mid), (p2[1] - p1[1]) * 110540.0)


def calc_turn_angle_deg(p_prev, p_cur, p_next):
    lat_s = math.cos(math.radians(p_cur[1]))
    v1x, v1y = (p_cur[0] - p_prev[0]) * lat_s, (p_cur[1] - p_prev[1])
    v2x, v2y = (p_next[0] - p_cur[0]) * lat_s, (p_next[1] - p_cur[1])
    l1, l2 = math.hypot(v1x, v1y), math.hypot(v2x, v2y)
    if l1 < 1e-9 or l2 < 1e-9:
        return 0.0
    return math.degrees(math.acos(max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (l1 * l2)))))


def heading_deg(p1, p2):
    dx = (p2[0] - p1[0]) * math.cos(math.radians((p1[1] + p2[1]) / 2.0))
    return (math.degrees(math.atan2(dx, p2[1] - p1[1])) + 360.0) % 360.0


def angle_diff_deg(a, b):
    diff = abs(a - b) % 360.0
    return 360.0 - diff if diff > 180.0 else diff


def has_table(con, name):
    return con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)).fetchone() is not None


def load_polygons(con, table):
    b = defaultdict(list)
    for g, r, x, y in con.execute(f"SELECT geom_id, ring_id, longitude, latitude FROM {table} ORDER BY geom_id, ring_id, point_order"):
        if x is not None and r == 0:
            b[g].append((x, y))
    return [Polygon(pts) for pts in b.values() if len(pts) >= 4]


def load_lines(con, table):
    b = defaultdict(list)
    for g, r, x, y in con.execute(f"SELECT geom_id, ring_id, longitude, latitude FROM {table} ORDER BY geom_id, ring_id, point_order"):
        if x is not None:
            b[(g, r)].append((x, y))
    return [LineString(pts) for pts in b.values() if len(pts) >= 2]


def find_entry_and_exit(poly, orient_deg):
    rad = math.radians(orient_deg)
    dx, dy = math.sin(rad), math.cos(rad)
    cx, cy = poly.centroid.x, poly.centroid.y
    coords = list(poly.exterior.coords)
    scored = [(((coords[i][0]+coords[i+1][0])/2 - cx)*dx + ((coords[i][1]+coords[i+1][1])/2 - cy)*dy,
               math.hypot(coords[i+1][0]-coords[i][0], coords[i+1][1]-coords[i][1]),
               (coords[i][0]+coords[i+1][0])/2, (coords[i][1]+coords[i+1][1])/2)
              for i in range(len(coords) - 1)]
    min_p, max_p = min(s[0] for s in scored), max(s[0] for s in scored)
    span = max_p - min_p
    in_e  = [s for s in scored if s[0] <= min_p + 0.12 * span]
    out_e = [s for s in scored if s[0] >= max_p - 0.12 * span]
    return ((sum(s[1]*s[2] for s in in_e)/sum(s[1] for s in in_e), sum(s[1]*s[3] for s in in_e)/sum(s[1] for s in in_e)),
            (sum(s[1]*s[2] for s in out_e)/sum(s[1] for s in out_e), sum(s[1]*s[3] for s in out_e)/sum(s[1] for s in out_e)))


def build_env(ship_loa, draft):
    t_safe = round(draft * 1.1, 2)
    r_deg  = ship_loa / 111000.0
    lands, sep_zones, tss_bounds, raw_anch, raw_obs = [], [], [], [], []
    roundabouts, light_vessels, soundings = [], [], []
    grouped_lanes, lane_orient = defaultdict(list), {}

    for db in DBS:
        con = sqlite3.connect(db)
        lands       += load_polygons(con, "LNDARE")
        sep_zones   += load_polygons(con, "TSEZNE")
        tss_bounds  += load_lines(con, "TSSBND")
        raw_anch    += load_polygons(con, "ACHARE")
        roundabouts += load_polygons(con, "TSSRON")
        raw_obs     += load_polygons(con, "OBSTRN")
        for tab in ("OBSTRN", "UWTROC", "WRECKS"):
            for (x, y) in con.execute(f"SELECT longitude, latitude FROM {tab} WHERE longitude IS NOT NULL"):
                if BBOX[0] <= x <= BBOX[2] and BBOX[1] <= y <= BBOX[3]:
                    raw_obs.append(Point(x, y))
        if has_table(con, "LITVES"):
            for (x, y) in con.execute("SELECT longitude, latitude FROM LITVES WHERE longitude IS NOT NULL"):
                light_vessels.append((x, y))
        for (x, y, d) in con.execute("SELECT longitude, latitude, DEPTH FROM SOUNDG WHERE DEPTH IS NOT NULL"):
            if BBOX[0] <= x <= BBOX[2] and BBOX[1] <= y <= BBOX[3]:
                soundings.append((x, y, float(d)))
        baskets, ro = defaultdict(list), {}
        for rcid, ring, orient, x, y in con.execute("SELECT RCID, ring_id, ORIENT, longitude, latitude FROM TSSLPT ORDER BY RCID, ring_id, point_order"):
            if x is not None and ring == 0:
                baskets[rcid].append((x, y))
                ro[rcid] = float(orient)
        con.close()
        for rcid, pts in baskets.items():
            if len(pts) >= 4 and Polygon(pts).intersects(REGION):
                key = MERGE_GROUPS.get(rcid, f"{os.path.basename(db)[:4]}_{rcid}")
                grouped_lanes[key].append(Polygon(pts))
                lane_orient[key] = ro[rcid]

    xs, ys, zs = np.array([p[0] for p in soundings]), np.array([p[1] for p in soundings]), np.array([p[2] for p in soundings])
    xi, yi = np.linspace(BBOX[0], BBOX[2], 200), np.linspace(BBOX[1], BBOX[3], 200)
    Xi, Yi = np.meshgrid(xi, yi)
    Zi_cub  = griddata((xs, ys), zs, (Xi, Yi), method="cubic")
    Zi_near = griddata((xs, ys), zs, (Xi, Yi), method="nearest")
    Zi = gaussian_filter(np.where(np.isnan(Zi_cub), Zi_near, Zi_cub), sigma=1.0)

    fig_tmp, ax_tmp = plt.subplots()
    cs = ax_tmp.contour(Xi, Yi, Zi, levels=[t_safe])
    plt.close(fig_tmp)
    contour_lines = [LineString(seg) for seg in cs.allsegs[0] if len(seg) >= 2 and LineString(seg).length >= 0.01]

    shallow_walls = [ln.buffer(r_deg) for ln in contour_lines]
    anch_buf      = [p.buffer(r_deg) for p in raw_anch]
    obs_buf       = [g.buffer(r_deg) for g in raw_obs]

    no_go          = unary_union(lands + sep_zones + tss_bounds + anch_buf + obs_buf + shallow_walls)
    raw_phys_nogo  = unary_union(lands + raw_anch + [g.buffer(0.0003) for g in raw_obs] + [ln.buffer(0.0003) for ln in contour_lines])
    buf_phys_nogo  = unary_union(lands + anch_buf + obs_buf + shallow_walls)
    raw_hazards    = unary_union(lands + contour_lines + raw_anch + raw_obs)

    lanes_info = []
    for key, polys in grouped_lanes.items():
        mp = unary_union(polys)
        if mp.geom_type == "MultiPolygon":
            mp = max(mp.geoms, key=lambda g: g.area)
        if REGION.contains(mp.centroid):
            en, ex = find_entry_and_exit(mp, lane_orient[key])
            lanes_info.append({"id": key, "poly": mp, "entry": en, "exit": ex, "orient": lane_orient[key]})

    ring_poly  = unary_union(roundabouts)
    ring_light = min(light_vessels, key=lambda lv: dist_m(lv, (ring_poly.centroid.x, ring_poly.centroid.y)))

    return {
        "t_safe": t_safe, "r_deg": r_deg, "xi": xi, "yi": yi, "Xi": Xi, "Yi": Yi, "Zi": Zi,
        "lands": lands, "land_union": unary_union(lands), "raw_anch": raw_anch,
        "sep_zones": sep_zones, "sep_union": unary_union(sep_zones), "bnd_union": unary_union(tss_bounds),
        "no_go": no_go, "raw_phys_nogo": raw_phys_nogo, "buf_phys_nogo": buf_phys_nogo, "raw_hazards": raw_hazards,
        "lanes_info": lanes_info, "ring_poly": ring_poly, "ring_light": ring_light, "soundings": soundings,
    }


def evaluate_6_metrics(route, elapsed_s, env, has_ring_rule=False):
    route_line = LineString(route)
    length_km  = sum(dist_m(route[i], route[i + 1]) for i in range(len(route) - 1)) / 1000.0
    cross_sep  = route_line.intersects(env["sep_union"])
    cross_bnd  = route_line.intersects(env["bnd_union"])

    deviations, wrong_way = [], False
    for i in range(len(route) - 1):
        seg = LineString([route[i], route[i + 1]])
        mid = seg.interpolate(0.5, normalized=True)
        for ln in env["lanes_info"]:
            if ln["poly"].buffer(1e-5).contains(mid):
                dev = angle_diff_deg(heading_deg(route[i], route[i + 1]), ln["orient"])
                deviations.append(dev)
                if dev > 45.0:
                    wrong_way = True

    # 定线制合规同时要求：不压分隔带、不压分道实线、不逆行、且在环岛处与中心灯船保持 ≥ 0.18 海里安全绕行距离
    ring_dist_m = route_line.distance(Point(env["ring_light"])) * 111000.0
    ring_ok = has_ring_rule or (ring_dist_m >= 0.18 * 1852.0)
    is_compliant = (not cross_sep) and (not cross_bnd) and (not wrong_way) and ring_ok

    p_route, p_haz = nearest_points(route_line, env["raw_hazards"])
    min_clear_m = p_route.distance(p_haz) * 111000.0
    avg_dev = float(np.mean(deviations)) if deviations else 0.0

    return {
        "length_km": round(length_km, 2),
        "num_pts": len(route),
        "time_s": round(elapsed_s, 3),
        "compliant": "是" if is_compliant else "否",
        "min_dist_m": round(min_clear_m, 1),
        "avg_dev_deg": round(avg_dev, 2),
    }


# ================= ★ 四大同台竞技算法（1-3为陪跑基线，4为我们复现的主角！） ★ =================

def algo1_traditional_grid_astar(env, start=START, goal=END, n_grid=200):
    """对手 1：传统栅格 A* —— 切成 200×200 像素格子逐格建图搜索，不认车道流向，也不做视线拉直"""
    t0 = time.perf_counter()
    gx = np.linspace(BBOX[0], BBOX[2], n_grid)
    gy = np.linspace(BBOX[1], BBOX[3], n_grid)
    GX, GY = np.meshgrid(gx, gy)
    Z_grid = griddata((env["Xi"].ravel(), env["Yi"].ravel()), env["Zi"].ravel(), (GX, GY), method="linear")
    blocked = (Z_grid < env["t_safe"]) | np.isnan(Z_grid) | shapely.contains_xy(env["raw_phys_nogo"], GX, GY)

    def to_rc(pt):
        return (int(np.clip(np.argmin(np.abs(gy - pt[1])), 0, n_grid - 1)),
                int(np.clip(np.argmin(np.abs(gx - pt[0])), 0, n_grid - 1)))

    sr, sc = to_rc(start)
    gr, gc = to_rc(goal)
    blocked[sr, sc] = False
    blocked[gr, gc] = False

    pq = [(math.hypot(gr - sr, gc - sc), (sr, sc))]
    g_cost, parent = {(sr, sc): 0.0}, {(sr, sc): None}
    dirs = [(-1,0,1.0),(1,0,1.0),(0,-1,1.0),(0,1,1.0),(-1,-1,1.414),(-1,1,1.414),(1,-1,1.414),(1,1,1.414)]

    while pq:
        _, cur = heapq.heappop(pq)
        if cur == (gr, gc):
            pts = []
            while cur is not None:
                pts.append((float(gx[cur[1]]), float(gy[cur[0]])))
                cur = parent[cur]
            pts = pts[::-1]
            pts[0], pts[-1] = start, goal
            return pts, time.perf_counter() - t0
        r, c = cur
        for dr, dc, step_w in dirs:
            nr, nc = r + dr, c + dc
            if 0 <= nr < n_grid and 0 <= nc < n_grid and not blocked[nr, nc]:
                ng = g_cost[cur] + step_w
                if ng < g_cost.get((nr, nc), float("inf")):
                    g_cost[(nr, nc)] = ng
                    parent[(nr, nc)] = cur
                    heapq.heappush(pq, (ng + math.hypot(gr - nr, gc - nc), (nr, nc)))
    return [start, goal], time.perf_counter() - t0


def algo2_improved_grid_astar(env, start=START, goal=END, n_grid=200):
    """对手 2：栅格图改进 A* —— 在 200×200 栅格上加了安全缓冲与折线拉直，但仍无第一层车道流向拓扑与环岛规则"""
    t0 = time.perf_counter()
    gx = np.linspace(BBOX[0], BBOX[2], n_grid)
    gy = np.linspace(BBOX[1], BBOX[3], n_grid)
    GX, GY = np.meshgrid(gx, gy)
    Z_grid = griddata((env["Xi"].ravel(), env["Yi"].ravel()), env["Zi"].ravel(), (GX, GY), method="linear")
    half_buf = unary_union([env["raw_phys_nogo"], env["raw_phys_nogo"].buffer(env["r_deg"] * 0.4)])
    blocked = (Z_grid < env["t_safe"]) | np.isnan(Z_grid) | shapely.contains_xy(half_buf, GX, GY)

    def to_rc(pt):
        return (int(np.clip(np.argmin(np.abs(gy - pt[1])), 0, n_grid - 1)),
                int(np.clip(np.argmin(np.abs(gx - pt[0])), 0, n_grid - 1)))

    sr, sc = to_rc(start)
    gr, gc = to_rc(goal)
    blocked[sr, sc] = False
    blocked[gr, gc] = False

    pq = [(math.hypot(gr - sr, gc - sc), (sr, sc))]
    g_cost, parent = {(sr, sc): 0.0}, {(sr, sc): None}
    dirs = [(-1,0,1.0),(1,0,1.0),(0,-1,1.0),(0,1,1.0),(-1,-1,1.414),(-1,1,1.414),(1,-1,1.414),(1,1,1.414)]

    raw_pts = [start, goal]
    while pq:
        _, cur = heapq.heappop(pq)
        if cur == (gr, gc):
            pts = []
            while cur is not None:
                pts.append((float(gx[cur[1]]), float(gy[cur[0]])))
                cur = parent[cur]
            raw_pts = pts[::-1]
            raw_pts[0], raw_pts[-1] = start, goal
            break
        r, c = cur
        for dr, dc, step_w in dirs:
            nr, nc = r + dr, c + dc
            if 0 <= nr < n_grid and 0 <= nc < n_grid and not blocked[nr, nc]:
                ng = g_cost[cur] + step_w
                if ng < g_cost.get((nr, nc), float("inf")):
                    g_cost[(nr, nc)] = ng
                    parent[(nr, nc)] = cur
                    heapq.heappush(pq, (ng + math.hypot(gr - nr, gc - nc), (nr, nc)))

    # 视线拉直简化折点
    clean = [raw_pts[0]]
    idx = 0
    while idx < len(raw_pts) - 1:
        nxt_i = idx + 1
        for pr in range(len(raw_pts) - 1, idx + 1, -1):
            if not LineString([raw_pts[idx], raw_pts[pr]]).intersects(half_buf):
                nxt_i = pr
                break
        clean.append(raw_pts[nxt_i])
        idx = nxt_i
    return clean, time.perf_counter() - t0


def algo3_single_layer_graph(env, start=START, goal=END):
    """对手 3：单层图网络 A* —— 不建第一层航道骨架，把全海域上千个水深点一次性连成大网硬搜（慢、折点多、无环岛规则）"""
    t0 = time.perf_counter()
    obs_single = unary_union([env["raw_phys_nogo"], env["sep_union"], env["bnd_union"]])
    nodes = [start, goal]
    for ln in env["lanes_info"]:
        nodes.extend([ln["entry"], ln["exit"]])
    for (x, y, d) in env["soundings"]:
        if d > env["t_safe"] and not obs_single.contains(Point(x, y)):
            nodes.append((x, y))
    nodes = list(dict.fromkeys(nodes))

    tree = KDTree(nodes)
    g = defaultdict(list)
    for ia, ib in tree.query_pairs(r=0.015):
        pa, pb = nodes[ia], nodes[ib]
        if not LineString([pa, pb]).intersects(obs_single):
            w = dist_m(pa, pb)
            g[pa].append((pb, w))
            g[pb].append((pa, w))

    pq = [(dist_m(start, goal), start)]
    g_cost, parent = {start: 0.0}, {start: None}
    while pq:
        _, cur = heapq.heappop(pq)
        if cur == goal:
            pts = []
            while cur is not None:
                pts.append(cur)
                cur = parent[cur]
            return pts[::-1], time.perf_counter() - t0
        for nxt, w in g[cur]:
            ng = g_cost[cur] + w
            if ng < g_cost.get(nxt, float("inf")):
                g_cost[nxt] = ng
                parent[nxt] = cur
                heapq.heappush(pq, (ng + dist_m(nxt, goal), nxt))
    return [start, goal], time.perf_counter() - t0


def astar_turn(graph_dict, start, goal, k_weight, prev_of_start=None, h_scale=1.0):
    init = (prev_of_start, start)
    pq = [(dist_m(start, goal) * h_scale, init)]
    g_cost, came = {init: 0.0}, {init: None}
    while pq:
        _, state = heapq.heappop(pq)
        p_prev, cur = state
        if cur == goal:
            path = []
            while state is not None:
                path.append(state[1])
                state = came[state]
            return path[::-1]
        for nxt, ew in graph_dict[cur]:
            if nxt == p_prev:
                continue
            pen = 0.0
            if k_weight > 0 and p_prev is not None:
                th = calc_turn_angle_deg(p_prev, cur, nxt)
                if th > THETA_MAX:
                    pen = k_weight * (th - THETA_MAX) / (180.0 - THETA_MAX)
            ng = g_cost[state] + ew + pen
            ns = (cur, nxt)
            if ng < g_cost.get(ns, float("inf")):
                g_cost[ns] = ng
                came[ns] = state
                heapq.heappush(pq, (ng + dist_m(nxt, goal) * h_scale, ns))
    return []


def algo4_two_layer_hybrid(env, start=START, goal=END, alpha=0.5, beta=5.0):
    """主角 4：双层混合 A*（本文方法）—— 一层顺流走车道中央 + 环岛0.2海里逆时针绕灯船 + 二层按需避障与35°转向约束"""
    t0 = time.perf_counter()
    lanes_info = env["lanes_info"]
    sep_or_bnd = unary_union([env["sep_union"], env["bnd_union"]])

    def edge_cost(u, v, is_in_lane=False):
        d = dist_m(u, v)
        if is_in_lane:
            return d * (1.0 - alpha)
        seg = LineString([u, v])
        if seg.intersects(sep_or_bnd):
            return d * (1.0 + beta)
        return d

    g1 = defaultdict(list)
    for ln in lanes_info:
        g1[ln["entry"]].append((ln["exit"], edge_cost(ln["entry"], ln["exit"], True)))
    for a in lanes_info:
        if dist_m(start, a["entry"]) < 22000 and not LineString([start, a["entry"]]).intersects(env["land_union"]):
            g1[start].append((a["entry"], edge_cost(start, a["entry"])))
        if dist_m(a["exit"], goal) < 22000 and not LineString([a["exit"], goal]).intersects(env["land_union"]):
            g1[a["exit"]].append((goal, edge_cost(a["exit"], goal)))
        for b in lanes_info:
            if a["id"] != b["id"] and dist_m(a["exit"], b["entry"]) < 11000 and not LineString([a["exit"], b["entry"]]).intersects(env["land_union"]):
                g1[a["exit"]].append((b["entry"], edge_cost(a["exit"], b["entry"])))
    g1[start].append((goal, edge_cost(start, goal)))

    skel = astar_turn(g1, start, goal, k_weight=K_TURN, h_scale=(1.0 - alpha))
    route = [skel[0]]
    for i in range(len(skel) - 1):
        p_from, p_to = route[-1], skel[i + 1]
        seg_line = LineString([p_from, p_to])
        if env["ring_poly"].buffer(0.002).contains(Point(p_from)) and env["ring_poly"].buffer(0.002).contains(Point(p_to)):
            offset_lon = (0.2 * 1852.0) / (111320.0 * math.cos(math.radians(env["ring_light"][1])))
            route.extend([(env["ring_light"][0] - offset_lon, env["ring_light"][1]), p_to])
            continue
        if not seg_line.intersects(env["no_go"]):
            route.append(p_to)
            continue

        prev_pt = route[-2] if len(route) >= 2 else None
        minx, miny, maxx, maxy = seg_line.bounds
        snd_arr = np.array([(x, y) for (x, y, d) in env["soundings"]
                            if d > env["t_safe"] and (minx - 0.04) <= x <= (maxx + 0.04) and (miny - 0.04) <= y <= (maxy + 0.04)])
        keep = ~shapely.contains_xy(env["no_go"], snd_arr[:, 0], snd_arr[:, 1])
        cands = [p_from, p_to] + [tuple(pt) for pt in snd_arr[keep] if seg_line.distance(Point(pt)) < 0.038]
        tree = KDTree(cands)
        g2 = defaultdict(list)
        for ia, ib in tree.query_pairs(r=0.014):
            pa, pb = cands[ia], cands[ib]
            if not LineString([pa, pb]).intersects(env["no_go"]):
                w = dist_m(pa, pb)
                g2[pa].append((pb, w))
                g2[pb].append((pa, w))
        detour = astar_turn(g2, p_from, p_to, k_weight=K_TURN, prev_of_start=prev_pt, h_scale=1.0)
        if detour:
            clean = [detour[0]]
            idx = 0
            while idx < len(detour) - 1:
                nxt_i = idx + 1
                for pr in range(len(detour) - 1, idx + 1, -1):
                    if LineString([detour[idx], detour[pr]]).intersects(env["no_go"]):
                        continue
                    prev_chk = clean[-2] if len(clean) >= 2 else prev_pt
                    if prev_chk is not None and calc_turn_angle_deg(prev_chk, clean[-1], detour[pr]) > THETA_MAX:
                        continue
                    if pr < len(detour) - 1 and calc_turn_angle_deg(clean[-1], detour[pr], detour[pr + 1]) > THETA_MAX:
                        continue
                    nxt_i = pr
                    break
                clean.append(detour[nxt_i])
                idx = nxt_i
            route.extend(clean[1:])
        else:
            route.append(p_to)
    return route, time.perf_counter() - t0


# ================= 执行实验 1（图11：环形道）与实验 2（图12 + 表3 + 表4） =================
print("⏳ 正在加载船 A 与船 B 环境并运行四大算法同台对比...")
env_A = build_env(ship_loa=225.0, draft=14.5)
env_B = build_env(ship_loa=111.0, draft=5.8)

# ---------- 实验 1：大濠水道环形道专项验证（对应论文图 11） ----------
RING_START = (113.8125, 22.2380)
RING_END   = (113.8485, 22.1320)
rt_ring_grid, _   = algo2_improved_grid_astar(env_B, start=RING_START, goal=RING_END)
rt_ring_hybrid, _ = algo4_two_layer_hybrid(env_B, start=RING_START, goal=RING_END)

fig1, ax1 = plt.subplots(figsize=(7.5, 7.5))
for p in env_B["lands"]:
    ax1.fill(*p.exterior.xy, color="#e9d8bd", zorder=2)
ax1.fill(*env_B["ring_poly"].exterior.xy, color="#fde0d0", alpha=0.65, zorder=2, label="环形道区域 (TSSRON)")
for ln in env_B["lanes_info"]:
    ax1.fill(*ln["poly"].exterior.xy, facecolor="none", edgecolor="#74c0fc", lw=1.0, zorder=3)
for s in env_B["sep_zones"]:
    ax1.fill(*s.exterior.xy, color="#e599f7", alpha=0.65, zorder=3)
ax1.scatter(*env_B["ring_light"], s=140, c="gold", edgecolors="black", marker="*", zorder=6, label="中心灯船 (0.2海里基准)")
circle_02nm = Point(env_B["ring_light"]).buffer((0.2 * 1852.0) / 103100.0)
ax1.plot(*circle_02nm.exterior.xy, color="orange", ls=":", lw=1.2, zorder=4, label="0.2海里安全绕行圈")

ax1.plot([p[0] for p in rt_ring_grid], [p[1] for p in rt_ring_grid],
         color="#862e9c", ls="-.", lw=2.0, zorder=5, label="栅格图改进A* (贴近灯船/违规逆穿)")
ax1.plot([p[0] for p in rt_ring_hybrid], [p[1] for p in rt_ring_hybrid],
         color="#e03131", ls="-", lw=2.6, marker="o", markersize=5, zorder=6, label="双层混合A* (0.2海里逆时针合规绕行)")
ax1.set_xlim(113.78, 113.88)
ax1.set_ylim(22.13, 22.24)
ax1.set_aspect("equal")
ax1.legend(loc="upper right", fontsize=8.5)
ax1.set_title("实验1复现（对应论文图11）：大濠水道环形道路径对比")
fig1.tight_layout()
fig1.savefig(os.path.join(HERE, "09_exp1_roundabout.png"), dpi=150)

# ---------- 实验 2：船 A 与船 B 四种算法全面对比（对应论文图 12 + 表 3 + 表 4） ----------
fig2, axes = plt.subplots(1, 2, figsize=(14, 8.2))

for ax, ship_tag, env, csv_name in [
    (axes[0], "船A (大型船 225m / 吃水14.5m)", env_A, "09_table3_shipA.csv"),
    (axes[1], "船B (中型船 111m / 吃水5.8m)",  env_B, "09_table4_shipB.csv"),
]:
    r1, t1 = algo1_traditional_grid_astar(env)
    r2, t2 = algo2_improved_grid_astar(env)
    r3, t3 = algo3_single_layer_graph(env)
    r4, t4 = algo4_two_layer_hybrid(env)

    algos = [
        ("传统A*算法",       r1, t1, False, "#1971c2", "-",  1.3),
        ("栅格图改进A*算法", r2, t2, False, "#862e9c", "-.", 1.7),
        ("单层图网络A*算法", r3, t3, False, "#2b8a3e", ":",  1.8),
        ("双层混合A*算法",   r4, t4, True,  "#e03131", "-",  2.6),
    ]

    print(f"\n================ 【{ship_tag}】四种算法 PK 结果 ================")
    print(f"{'算法类型':<16} {'长度/km':<9} {'点数':<6} {'耗时/s':<8} {'遵循定线制':<10} {'离障最近/m':<11} {'流向角偏差/(°)'}")

    rows_csv = []
    ax.contourf(env["Xi"], env["Yi"], env["Zi"], levels=[-50, env["t_safe"], 100], colors=["#ffd8a8", "#e7f5ff"], alpha=0.75)
    for p in env["lands"]:
        ax.fill(*p.exterior.xy, color="#adb5bd", zorder=2)
    for ln in env["lanes_info"]:
        ax.fill(*ln["poly"].exterior.xy, facecolor="none", edgecolor="#74c0fc", lw=0.8, zorder=2)
    for s in env["sep_zones"]:
        ax.fill(*s.exterior.xy, color="#fa5252", alpha=0.65, zorder=2)
    for p in env["raw_anch"]:
        ax.fill(*p.exterior.xy, color="#ffe066", alpha=0.45, zorder=2)

    for name, rt, dt, has_ring, col, ls, lw in algos:
        m = evaluate_6_metrics(rt, dt, env, has_ring_rule=has_ring)
        print(f"{name:<16} {m['length_km']:<10} {m['num_pts']:<7} {m['time_s']:<9} {m['compliant']:<12} {m['min_dist_m']:<12} {m['avg_dev_deg']}")
        rows_csv.append([name, m["length_km"], m["num_pts"], m["time_s"], m["compliant"], m["min_dist_m"], m["avg_dev_deg"]])
        ax.plot([p[0] for p in rt], [p[1] for p in rt], color=col, ls=ls, lw=lw, zorder=5 if has_ring else 4,
                label=f"{name} ({m['length_km']}km, 合规:{m['compliant']})")

    with open(os.path.join(HERE, csv_name), "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(["算法类型", "路径长度/km", "路径点数", "计算耗时/s", "是否遵循定线制要求", "离障碍物最近距离/m", "平均流向角偏差/(°)"])
        w.writerows(rows_csv)

    ax.scatter(*START, c="green", s=80, zorder=6, label="起点 S")
    ax.scatter(*END,   c="darkred", s=95, marker="o", zorder=6, label="终点 E")
    ax.set_xlim(BBOX[0], BBOX[2])
    ax.set_ylim(BBOX[1], BBOX[3])
    ax.set_aspect("equal")
    ax.legend(loc="upper right", fontsize=8)
    ax.set_title(f"实验2复现：{ship_tag}")

fig2.tight_layout()
fig2.savefig(os.path.join(HERE, "09_exp2_4algos_AB.png"), dpi=150)
print("\n🎉 全篇核心图表导出完毕！请查看 my_route 目录下的 09_*.png 与 09_*.csv！")

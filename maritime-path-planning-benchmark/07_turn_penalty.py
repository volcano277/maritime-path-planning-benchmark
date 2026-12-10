#07（阶段 4）：补齐源码缺失的核心创新点 —— 转向角惩罚函数 P(θ_tun)
#对应论文 2.3 节式(31)-(33)：当拐弯角 > 35° 时加收“急转弯罚款”

import os
import math
import heapq
import sqlite3
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import griddata
from scipy.spatial import KDTree
from shapely.geometry import Polygon, LineString, Point, box
from shapely.ops import unary_union

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

HERE   = os.path.dirname(os.path.abspath(__file__))
ROOT   = os.path.dirname(HERE)
DBS    = [os.path.join(ROOT, "CN484211(1).db"), os.path.join(ROOT, "CN38HKMO(1).db")]
BBOX   = (113.7518, 22.0206, 113.9396, 22.2871)
REGION = box(*BBOX)
MERGE_GROUPS = {903: "M1", 782: "M1", 766: "M2", 905: "M2", 776: "M3", 897: "M3"}

# ================= 1. 参数配置区 =================
SHIP_NAME = "船A"
SHIP_LOA  = 225.0
DRAFT     = 14.5
ALPHA     = 0.5
BETA      = 5.0

THETA_MAX = 35.0      # 论文表1：船舶最大安全舵角阈值 = 35°
K_TURN    = 2000.0    # 急转弯惩罚权重（单位：米；）

T_SAFE = round(DRAFT * 1.1, 2)
R_DEG  = SHIP_LOA / 111000.0
START  = (113.811235, 22.242958)
END    = (113.883076, 22.045219)


def dist_m(p1, p2):
    lat_mid = math.radians((p1[1] + p2[1]) / 2.0)
    return math.hypot((p2[0] - p1[0]) * 111320.0 * math.cos(lat_mid), (p2[1] - p1[1]) * 110540.0)


# ================= 计算拐弯角与急转弯罚款 =================
def calc_turn_angle_deg(p_prev, p_cur, p_next):
    #参数：p_prev (前一点), p_cur (当前点), p_next (下一点) 计算三点形成的拐弯角度

    lat_scale = math.cos(math.radians(p_cur[1]))
    v1x, v1y = (p_cur[0] - p_prev[0]) * lat_scale, (p_cur[1] - p_prev[1])   # 进入当前站的车头向量
    v2x, v2y = (p_next[0] - p_cur[0]) * lat_scale, (p_next[1] - p_cur[1])   # 驶向下一站的车头向量
    len1, len2 = math.hypot(v1x, v1y), math.hypot(v2x, v2y)
    if len1 < 1e-9 or len2 < 1e-9:
        return 0.0
    cos_val = max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (len1 * len2)))
    return math.degrees(math.acos(cos_val))


def turn_penalty(theta_deg, k_weight):#参数：theta_deg (角度), k_weight (惩罚权重)35° 按超出比例线性惩罚

    if theta_deg <= THETA_MAX:
        return 0.0
    return k_weight * (theta_deg - THETA_MAX) / (180.0 - THETA_MAX)

#参数：graph_dict (图字典), start (起点), goal (终点), k_weight (转向惩罚权重), prev_of_start (起点前一站), h_scale (启发式缩放)
def astar_with_turn_penalty(graph_dict, start, goal, k_weight=0.0, prev_of_start=None, h_scale=1.0):
  
    init_state = (prev_of_start, start)
    open_pq = [(dist_m(start, goal) * h_scale, init_state)]
    g_cost  = {init_state: 0.0}
    came    = {init_state: None}

    while open_pq:
        _, state = heapq.heappop(open_pq)
        p_prev, cur = state
        if cur == goal:
            path = []
            while state is not None:
                path.append(state[1])
                state = came[state]
            return path[::-1]

        for nxt, edge_w in graph_dict[cur]:
            if nxt == p_prev:
                continue
            pen = turn_penalty(calc_turn_angle_deg(p_prev, cur, nxt), k_weight) if (k_weight > 0 and p_prev is not None) else 0.0
            ng  = g_cost[state] + edge_w + pen      # 论文式(33)：路费 + 急转弯罚款
            nxt_state = (cur, nxt)
            if ng < g_cost.get(nxt_state, float("inf")):
                g_cost[nxt_state] = ng
                came[nxt_state]   = state
                heapq.heappush(open_pq, (ng + dist_m(nxt, goal) * h_scale, nxt_state))
    return []


# ================= 2. 环境与双层搜索主流程 =================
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


lands, sep_zones, tss_bounds, anchorages, hazard_obs = [], [], [], [], []
roundabouts, light_vessels, soundings = [], [], []
grouped_lanes, lane_orient = defaultdict(list), {}

for db in DBS:
    con = sqlite3.connect(db)
    lands       += load_polygons(con, "LNDARE")
    sep_zones   += load_polygons(con, "TSEZNE")
    tss_bounds  += load_lines(con, "TSSBND")
    anchorages  += [p.buffer(R_DEG) for p in load_polygons(con, "ACHARE")]
    roundabouts += load_polygons(con, "TSSRON")
    hazard_obs  += [p.buffer(R_DEG) for p in load_polygons(con, "OBSTRN")]
    for tab in ("OBSTRN", "UWTROC", "WRECKS"):
        for (x, y) in con.execute(f"SELECT longitude, latitude FROM {tab} WHERE longitude IS NOT NULL"):
            if BBOX[0] <= x <= BBOX[2] and BBOX[1] <= y <= BBOX[3]:
                hazard_obs.append(Point(x, y).buffer(R_DEG))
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
Zi = griddata((xs, ys), zs, (Xi, Yi), method="cubic")
fig_tmp, ax_tmp = plt.subplots()
cs = ax_tmp.contour(Xi, Yi, Zi, levels=[T_SAFE])
plt.close(fig_tmp)
shallow_walls = [LineString(seg).buffer(0.0004) for seg in cs.allsegs[0] if len(seg) >= 2]

land_union = unary_union(lands)
no_go      = unary_union(lands + sep_zones + tss_bounds + anchorages + hazard_obs + shallow_walls)
ring_poly  = unary_union(roundabouts)
ring_light = min(light_vessels, key=lambda lv: dist_m(lv, (ring_poly.centroid.x, ring_poly.centroid.y)))

lanes_info = []
for key, polys in grouped_lanes.items():
    mp = unary_union(polys)
    if mp.geom_type == "MultiPolygon":
        mp = max(mp.geoms, key=lambda g: g.area)
    if REGION.contains(mp.centroid):
        en, ex = find_entry_and_exit(mp, lane_orient[key])
        lanes_info.append({"id": key, "poly": mp, "entry": en, "exit": ex, "orient": lane_orient[key]})


def run_hybrid_planner(k_turn_val):
    """封装成函数：传入不同的 k_turn_val，直接对比‘无转向惩罚’vs‘有转向惩罚’！"""
    g1 = defaultdict(list)
    for ln in lanes_info:
        g1[ln["entry"]].append((ln["exit"], dist_m(ln["entry"], ln["exit"]) * (1.0 - ALPHA)))
    for a in lanes_info:
        if dist_m(START, a["entry"]) < 22000 and not LineString([START, a["entry"]]).intersects(land_union):
            g1[START].append((a["entry"], dist_m(START, a["entry"])))
        if dist_m(a["exit"], END) < 22000 and not LineString([a["exit"], END]).intersects(land_union):
            g1[a["exit"]].append((END, dist_m(a["exit"], END)))
        for b in lanes_info:
            if a["id"] != b["id"] and dist_m(a["exit"], b["entry"]) < 11000 and not LineString([a["exit"], b["entry"]]).intersects(land_union):
                g1[a["exit"]].append((b["entry"], dist_m(a["exit"], b["entry"])))
    g1[START].append((END, dist_m(START, END) * (1.0 + BETA)))

    skel = astar_with_turn_penalty(g1, START, END, k_weight=k_turn_val, h_scale=(1.0 - ALPHA))

    route = [skel[0]]
    for i in range(len(skel) - 1):
        p_from, p_to = route[-1], skel[i + 1]
        seg_line = LineString([p_from, p_to])
        if ring_poly.buffer(0.002).contains(Point(p_from)) and ring_poly.buffer(0.002).contains(Point(p_to)):
            offset_lon = (0.2 * 1852.0) / (111320.0 * math.cos(math.radians(ring_light[1])))
            route.extend([(ring_light[0] - offset_lon, ring_light[1]), p_to])
            continue
        if not seg_line.intersects(no_go):
            route.append(p_to)
            continue

        cands = [p_from, p_to] + [(x, y) for (x, y, d) in soundings
                                  if d > T_SAFE and seg_line.distance(Point(x, y)) < 0.032 and not no_go.contains(Point(x, y))]
        tree = KDTree(cands)
        g2 = defaultdict(list)
        for ia, ib in tree.query_pairs(r=0.011):
            pa, pb = cands[ia], cands[ib]
            if not LineString([pa, pb]).intersects(no_go):
                w = dist_m(pa, pb)
                g2[pa].append((pb, w))
                g2[pb].append((pa, w))

        prev_pt = route[-2] if len(route) >= 2 else None
        detour = astar_with_turn_penalty(g2, p_from, p_to, k_weight=k_turn_val, prev_of_start=prev_pt, h_scale=1.0)
        if detour:
            # 视线简化时同样守住“不制造 > THETA_MAX 急转弯”的底线！
            if k_turn_val == 0:
                clean = [detour[0]]
                idx = 0
                while idx < len(detour) - 1:
                    nxt_i = idx + 1
                    for pr in range(len(detour) - 1, idx + 1, -1):
                        if not LineString([detour[idx], detour[pr]]).intersects(no_go):
                            nxt_i = pr
                            break
                    clean.append(detour[nxt_i])
                    idx = nxt_i
                route.extend(clean[1:])
            else:
                # 开启转向约束时：只有简化后拐角不超过 THETA_MAX 才允许拉直合并
                clean = [detour[0]]
                idx = 0
                while idx < len(detour) - 1:
                    nxt_i = idx + 1
                    for pr in range(len(detour) - 1, idx + 1, -1):
                        if LineString([detour[idx], detour[pr]]).intersects(no_go):
                            continue
                        prev_check = clean[-2] if len(clean) >= 2 else prev_pt
                        if prev_check is not None and calc_turn_angle_deg(prev_check, clean[-1], detour[pr]) > THETA_MAX:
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
    return route


def route_turn_stats(route):
    turns = [calc_turn_angle_deg(route[i - 1], route[i], route[i + 1]) for i in range(1, len(route) - 1)]
    return max(turns), [round(t, 1) for t in turns]


# 同时跑两次：K_TURN = 0（师兄原版无惩罚） vs K_TURN = 2000（补齐论文转向惩罚）
route_no_pen   = run_hybrid_planner(0.0)
route_with_pen = run_hybrid_planner(K_TURN)

max_t0, turns0 = route_turn_stats(route_no_pen)
max_t1, turns1 = route_turn_stats(route_with_pen)
km0 = sum(dist_m(route_no_pen[i], route_no_pen[i+1]) for i in range(len(route_no_pen)-1)) / 1000.0
km1 = sum(dist_m(route_with_pen[i], route_with_pen[i+1]) for i in range(len(route_with_pen)-1)) / 1000.0

print(f"📊 [无转向惩罚 (原代码)] 长度={km0:.2f}km | 点数={len(route_no_pen)} | 最大拐弯角={max_t0:.1f}° | 各拐点角度={turns0}")
print(f"📊 [加转向惩罚 (补齐论文公式)] 长度={km1:.2f}km | 点数={len(route_with_pen)} | 最大拐弯角={max_t1:.1f}° | 各拐点角度={turns1}")

# 局部放大画右下角锚地绕弯处
fig, (ax_all, ax_zoom) = plt.subplots(1, 2, figsize=(13, 6.8))
for ax in (ax_all, ax_zoom):
    ax.contourf(Xi, Yi, Zi, levels=[-50, T_SAFE, 100], colors=["#ffd8a8", "#e7f5ff"], alpha=0.8)
    ax.contour(Xi, Yi, Zi, levels=[T_SAFE], colors="#d9480f", linewidths=0.9)
    for p in lands:
        ax.fill(*p.exterior.xy, color="#adb5bd", zorder=2)
    for ln in lanes_info:
        ax.fill(*ln["poly"].exterior.xy, facecolor="none", edgecolor="#1971c2", lw=0.9, zorder=3)
    for p in anchorages:
        ax.fill(*p.exterior.xy, color="#fcc419", alpha=0.55, zorder=3)
    ax.plot([p[0] for p in route_no_pen], [p[1] for p in route_no_pen],
            "b--o", lw=1.8, markersize=5, zorder=4, label=f"无转向惩罚 (最大拐角 {max_t0:.1f}°)")
    ax.plot([p[0] for p in route_with_pen], [p[1] for p in route_with_pen],
            "r-o", lw=2.5, markersize=5, zorder=5, label=f"加转向惩罚 (最大拐角 {max_t1:.1f}°)")
    ax.set_aspect("equal")

ax_all.set_xlim(BBOX[0], BBOX[2])
ax_all.set_ylim(BBOX[1], BBOX[3])
ax_all.set_title(f"{SHIP_NAME} 全景对比")
ax_all.legend(loc="upper right", fontsize=8.5)

ax_zoom.set_xlim(113.835, 113.895)
ax_zoom.set_ylim(22.038, 22.118)
ax_zoom.set_title("局部放大：锚地绕弯处对比")
ax_zoom.legend(loc="upper right", fontsize=8.5)

fig.tight_layout()
out_png = os.path.join(HERE, f"07_turn_compare_{SHIP_NAME}.png")
fig.savefig(out_png, dpi=150)
print(f"已保存对比图：{out_png}")
 
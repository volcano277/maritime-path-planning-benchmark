#06:（阶段 3）：双层混合路径规划 —— 第一层给合规骨架，遇到封路/浅滩/锚地时启动第二层局部绕行.
#对应论文 2.2 节与2.4 节（图 8 双层混合搜索流程）

import os
import time
import math
import heapq
import sqlite3
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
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

# ================= 1. 实验配置区=================
SHIP_NAME = "船A"
SHIP_LOA  = 225.0             # 船B=111.0m，船A=225.0m
DRAFT     = 14.5              # 船B=5.8m，  船A=14.5m
ALPHA     = 0.5               
BETA      = 5.0                

T_SAFE = round(DRAFT * 1.1, 2) # 安全水深 (船B=6.38m, 船A=15.95m)
R_DEG  = SHIP_LOA / 111000.0   # 1倍船长安全膨胀距离(度)

START = (113.811235, 22.242958)
END   = (113.883076, 22.045219)


def dist_m(p1, p2):
    lat_mid = math.radians((p1[1] + p2[1]) / 2.0)
    return math.hypot((p2[0] - p1[0]) * 111320.0 * math.cos(lat_mid), (p2[1] - p1[1]) * 110540.0)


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
    scored = [(( (coords[i][0]+coords[i+1][0])/2 - cx)*dx + ((coords[i][1]+coords[i+1][1])/2 - cy)*dy,
               math.hypot(coords[i+1][0]-coords[i][0], coords[i+1][1]-coords[i][1]),
               (coords[i][0]+coords[i+1][0])/2, (coords[i][1]+coords[i+1][1])/2)
              for i in range(len(coords) - 1)]
    min_p, max_p = min(s[0] for s in scored), max(s[0] for s in scored)
    span = max_p - min_p
    in_e  = [s for s in scored if s[0] <= min_p + 0.12 * span]
    out_e = [s for s in scored if s[0] >= max_p - 0.12 * span]
    en = (sum(s[1]*s[2] for s in in_e)/sum(s[1] for s in in_e), sum(s[1]*s[3] for s in in_e)/sum(s[1] for s in in_e))
    ex = (sum(s[1]*s[2] for s in out_e)/sum(s[1] for s in out_e), sum(s[1]*s[3] for s in out_e)/sum(s[1] for s in out_e))
    return en, ex


def astar_search(graph_dict, start, goal, h_scale=1.0):
    """通用 20 行 A*：第一层宏观路网和第二层局部水深小路网都用它！"""
    open_pq = [(dist_m(start, goal) * h_scale, start)]
    g_cost, parent = {start: 0.0}, {start: None}
    while open_pq:
        _, cur = heapq.heappop(open_pq)
        if cur == goal:
            path = []
            while cur is not None:
                path.append(cur)
                cur = parent[cur]
            return path[::-1]
        for nxt, w in graph_dict[cur]:
            ng = g_cost[cur] + w
            if ng < g_cost.get(nxt, float("inf")):
                g_cost[nxt] = ng
                parent[nxt] = cur
                heapq.heappush(open_pq, (ng + dist_m(nxt, goal) * h_scale, nxt))
    return []


# ================= 2. 组装阶段1环境 + 阶段2第一层骨架 =================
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
no_go = unary_union(lands + sep_zones + tss_bounds + anchorages + hazard_obs + shallow_walls)
ring_poly = unary_union(roundabouts)
ring_light = min(light_vessels, key=lambda lv: dist_m(lv, (ring_poly.centroid.x, ring_poly.centroid.y)))

# 建第一层宏观图并搜出骨架
lanes_info = []
for key, polys in grouped_lanes.items():
    mp = unary_union(polys)
    if mp.geom_type == "MultiPolygon":
        mp = max(mp.geoms, key=lambda g: g.area)
    if REGION.contains(mp.centroid):
        en, ex = find_entry_and_exit(mp, lane_orient[key])
        lanes_info.append({"id": key, "poly": mp, "entry": en, "exit": ex, "orient": lane_orient[key]})

t0 = time.perf_counter()
g_layer1 = defaultdict(list)
for ln in lanes_info:
    g_layer1[ln["entry"]].append((ln["exit"], dist_m(ln["entry"], ln["exit"]) * (1.0 - ALPHA)))
for a in lanes_info:
    if dist_m(START, a["entry"]) < 22000 and not LineString([START, a["entry"]]).intersects(land_union):
        g_layer1[START].append((a["entry"], dist_m(START, a["entry"])))
    if dist_m(a["exit"], END) < 22000 and not LineString([a["exit"], END]).intersects(land_union):
        g_layer1[a["exit"]].append((END, dist_m(a["exit"], END)))
    for b in lanes_info:
        if a["id"] != b["id"] and dist_m(a["exit"], b["entry"]) < 11000 and not LineString([a["exit"], b["entry"]]).intersects(land_union):
            g_layer1[a["exit"]].append((b["entry"], dist_m(a["exit"], b["entry"])))
g_layer1[START].append((END, dist_m(START, END) * (1.0 + BETA)))

skeleton = astar_search(g_layer1, START, END, h_scale=(1.0 - ALPHA))


# =================  3.逐段检查 + 第二层水深点局部绕行  =================
def straighten_path(pts, hazard_zone):
    """视线拉直：如果第 i 个点能直接看到第 j 个点且中间不撞禁区，就把中间多余的折点省掉！"""
    if len(pts) <= 2:
        return pts
    clean = [pts[0]]
    idx = 0
    while idx < len(pts) - 1:
        nxt_idx = idx + 1
        for probe in range(len(pts) - 1, idx + 1, -1):
            if not LineString([pts[idx], pts[probe]]).intersects(hazard_zone):
                nxt_idx = probe
                break
        clean.append(pts[nxt_idx])
        idx = nxt_idx
    return clean


final_route = [skeleton[0]]
for i in range(len(skeleton) - 1): #n个点就有n-1段路
    p_from = final_route[-1]
    p_to   = skeleton[i + 1]
    seg_line = LineString([p_from, p_to])

    # 情况 A：这段路两端都在环形道边上 -> 插入灯船西侧 0.2 海里（370.4米）逆时针绕行点
    if ring_poly.buffer(0.002).contains(Point(p_from)) and ring_poly.buffer(0.002).contains(Point(p_to)):
        offset_lon = (0.2 * 1852.0) / (111320.0 * math.cos(math.radians(ring_light[1])))
        ring_wp = (ring_light[0] - offset_lon, ring_light[1])  # 南下过环岛时从灯船西侧逆时针绕过
        final_route.extend([ring_wp, p_to])
        print(f"第 {i+1} 段进入了环岛，插入距灯船 0.2 海里的逆时针绕行点")
        continue

    # 情况 B：段路安全，没碰任何禁区 
    if not seg_line.intersects(no_go):
        final_route.append(p_to)
        continue

    # 情况 C：这段路撞上了浅滩或锚地 -> 启动第二层局部水深点绕行
    print(f" 第 {i+1} 段撞上禁区（锚地/浅滩),检查附近可用水深点并启动第二层局部绕行")
    candidates = [p_from, p_to]
    for (x, y, d) in soundings:
        pt = (x, y)
        # 只挑1.水深大于安全水深 T_SAFE；2.离当前冲突段约 3.5km 内；3.没踩进禁区 的水深点
        if d > T_SAFE and seg_line.distance(Point(pt)) < 0.032 and not no_go.contains(Point(pt)):
            candidates.append(pt) 

    # 用 KDTree 把相距 1.2km (0.011°) 以内且连线不撞禁区的安全水深点连成局部小路网
    tree = KDTree(candidates)
    g_layer2 = defaultdict(list)
    for idx_a, idx_b in tree.query_pairs(r=0.011):
        pa, pb = candidates[idx_a], candidates[idx_b]
        if not LineString([pa, pb]).intersects(no_go):
            w = dist_m(pa, pb)
            g_layer2[pa].append((pb, w))
            g_layer2[pb].append((pa, w))

    detour = astar_search(g_layer2, p_from, p_to, h_scale=1.0)
    if detour:
        detour_clean = straighten_path(detour, no_go)
        print(f"该段可局部绕行，原始候选水深点 {len(candidates)} 个，绕行折点 {len(detour_clean)} 个")
        final_route.extend(detour_clean[1:])
    else:
        print("局部候选点未能连通，保留原段")
        final_route.append(p_to)

elapsed_s = time.perf_counter() - t0
total_km = sum(dist_m(final_route[k], final_route[k + 1]) for k in range(len(final_route) - 1)) / 1000.0
print(f"\n [{SHIP_NAME}] 双层混合规划完成总长: {total_km:.2f} km，航点数: {len(final_route)} 个，耗时: {elapsed_s:.3f} s")

# ================= 4. 画图对比：第一层违规骨架(虚线) vs 双层安全航线(实线) =================
fig, ax = plt.subplots(figsize=(9.5, 9))
ax.contourf(Xi, Yi, Zi, levels=[-50, T_SAFE, 100], colors=["#ffd8a8", "#e7f5ff"], alpha=0.8)
ax.contour(Xi, Yi, Zi, levels=[T_SAFE], colors="#d9480f", linewidths=0.9)
for p in lands:
    ax.fill(*p.exterior.xy, color="#adb5bd", zorder=2)
for g in roundabouts:
    ax.fill(*g.exterior.xy, color="#fcc2d7", alpha=0.45, zorder=2)
for ln in lanes_info:
    ax.fill(*ln["poly"].exterior.xy, facecolor="none", edgecolor="#1971c2", lw=1.0, zorder=3)
for p in sep_zones:
    ax.fill(*p.exterior.xy, color="#fa5252", alpha=0.7, zorder=3)
for p in anchorages:
    ax.fill(*p.exterior.xy, color="#fcc419", alpha=0.55, zorder=3)
ax.scatter(*ring_light, s=130, c="gold", edgecolors="black", marker="*", zorder=6)

# 画第一层原始骨架（灰色虚线）
ax.plot([p[0] for p in skeleton], [p[1] for p in skeleton],
        color="#495057", ls="--", lw=1.6, zorder=4)

# 画双层混合最终安全航线（鲜红粗实线）
ax.plot([p[0] for p in final_route], [p[1] for p in final_route],
        color="#e03131", lw=2.8, marker="o", markersize=5, zorder=5)
ax.scatter(*START, c="blue",   s=95,  marker="o", zorder=6)
ax.scatter(*END,   c="purple", s=115, marker="X", zorder=6)

legend_items = [
    Patch(facecolor="#ffd8a8", edgecolor="#d9480f", label=f"浅水不可航区 (<{T_SAFE}m)"),
    Patch(facecolor="#e7f5ff", edgecolor="none", label=f"深水可航区 (≥{T_SAFE}m)"),
    Patch(facecolor="#adb5bd", edgecolor="none", label="陆地与岛屿"),
    Patch(facecolor="none", edgecolor="#1971c2", lw=1.1, label="通航分道 (TSSLPT)"),
    Patch(facecolor="#fa5252", alpha=0.7, label="中央分隔带"),
    Patch(facecolor="#fcc2d7", alpha=0.6, label="环形道 (TSSRON)"),
    Patch(facecolor="#fcc419", alpha=0.6, label="锚地禁区 (ACHARE)"),
    Line2D([0], [0], marker="*", color="w", markerfacecolor="gold", markeredgecolor="black", markersize=11, label="中心灯船"),
    Line2D([0], [0], color="#495057", ls="--", lw=1.6, label="仅第一层骨架 (撞锚地/贴灯船)"),
    Line2D([0], [0], color="#e03131", lw=2.6, marker="o", markersize=5, label=f"双层混合航线 ({total_km:.2f}km, {len(final_route)}点)"),
    Line2D([0], [0], marker="o", color="w", markerfacecolor="blue", markersize=9, label="起点 S"),
    Line2D([0], [0], marker="X", color="w", markerfacecolor="purple", markersize=9, label="终点 E"),
]

ax.set_xlim(BBOX[0], BBOX[2])
ax.set_ylim(BBOX[1], BBOX[3])
ax.set_aspect("equal")
ax.legend(handles=legend_items, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8.5, frameon=True)
ax.set_title(f"阶段3完成：{SHIP_NAME} 双层混合规划 ({total_km:.2f} km / {len(final_route)} 点 / {elapsed_s:.2f} s)")
fig.tight_layout()
out_png = os.path.join(HERE, f"06_hybrid_{SHIP_NAME}.png")
fig.savefig(out_png, dpi=150)
print(f" 已出对比图：{out_png}")

#05（阶段 2 收尾）：搭建第一层规则有向图 + 手写 20 行 A* 搜出骨架航线
#对应论文 2.1 节 和 2.3 节式(28)-(30)：用“走车道打折(α) + 抄近路重罚(β)

import os
import math
import heapq
import sqlite3
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.geometry import Polygon, LineString, box
from shapely.ops import unary_union

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

HERE   = os.path.dirname(os.path.abspath(__file__))
ROOT   = os.path.dirname(HERE)
DBS    = [os.path.join(ROOT, "CN484211(1).db"), os.path.join(ROOT, "CN38HKMO(1).db")]
BBOX   = (113.7518, 22.0206, 113.9396, 22.2871)
REGION = box(*BBOX)
MERGE_GROUPS = {903: "M1", 782: "M1", 766: "M2", 905: "M2", 776: "M3", 897: "M3"}

# ================= 1. 核心规则权重参数（对应论文表 2） =================
ALPHA = 0.5   # 车道内折扣系数 (0 ~ 0.9)：0.5 
BETA  = 5  # 违规抄近道惩罚系数 (0 ~ 15)：5.0

START = (113.811235, 22.242958)  # 起点 S
END   = (113.883076, 22.045219)  # 终点 E

def dist_m(p1, p2):
    """把两个经纬度点的距离换算成真实的【米】（经度方向乘 cos(纬度) 修正地球曲率）"""
    lat_mid = math.radians((p1[1] + p2[1]) / 2.0)
    dx = (p2[0] - p1[0]) * 111320.0 * math.cos(lat_mid)
    dy = (p2[1] - p1[1]) * 110540.0
    return math.hypot(dx, dy)

#算车道出口和入口中点
def find_entry_and_exit(poly, orient_deg):
    rad = math.radians(orient_deg)
    dx, dy = math.sin(rad), math.cos(rad)
    cx, cy = poly.centroid.x, poly.centroid.y
    coords = list(poly.exterior.coords)
    scored = []
    for i in range(len(coords) - 1):
        p1, p2 = coords[i], coords[i + 1]
        mx, my = (p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2
        scored.append(((mx - cx) * dx + (my - cy) * dy, math.hypot(p2[0] - p1[0], p2[1] - p1[1]), mx, my))
    min_p, max_p = min(s[0] for s in scored), max(s[0] for s in scored)
    span = max_p - min_p
    in_e  = [s for s in scored if s[0] <= min_p + 0.12 * span]
    out_e = [s for s in scored if s[0] >= max_p - 0.12 * span]
    entry_pt = (sum(s[1] * s[2] for s in in_e) / sum(s[1] for s in in_e),
                sum(s[1] * s[3] for s in in_e) / sum(s[1] for s in in_e))
    exit_pt  = (sum(s[1] * s[2] for s in out_e) / sum(s[1] for s in out_e),
                sum(s[1] * s[3] for s in out_e) / sum(s[1] for s in out_e))
    return entry_pt, exit_pt


# ================= 2. 读取陆地与 12 条有向车道 =================（黑盒）
grouped_lanes, lane_orient, lands = defaultdict(list), {}, []
for db in DBS:
    con = sqlite3.connect(db)
    lnd_b = defaultdict(list)
    for gid, ring, x, y in con.execute("SELECT geom_id, ring_id, longitude, latitude FROM LNDARE ORDER BY geom_id, ring_id, point_order"):
        if x is not None and ring == 0:
            lnd_b[gid].append((x, y))
    lands += [Polygon(pts) for pts in lnd_b.values() if len(pts) >= 4]

    baskets, rcid_orient = defaultdict(list), {}
    for rcid, ring, orient, x, y in con.execute("SELECT RCID, ring_id, ORIENT, longitude, latitude FROM TSSLPT ORDER BY RCID, ring_id, point_order"):
        if x is not None and ring == 0:
            baskets[rcid].append((x, y))
            rcid_orient[rcid] = float(orient)
    con.close()
    for rcid, pts in baskets.items():
        if len(pts) >= 4 and Polygon(pts).intersects(REGION):
            key = MERGE_GROUPS.get(rcid, f"{os.path.basename(db)[:4]}_{rcid}")
            grouped_lanes[key].append(Polygon(pts))
            lane_orient[key] = rcid_orient[rcid]

land_union = unary_union(lands)
lanes_info = []
for key, polys in grouped_lanes.items():
    mp = unary_union(polys)
    if mp.geom_type == "MultiPolygon":
        mp = max(mp.geoms, key=lambda g: g.area)
    #规定界限    
    if REGION.contains(mp.centroid):
        en, ex = find_entry_and_exit(mp, lane_orient[key])
        lanes_info.append({"id": key, "poly": mp, "entry": en, "exit": ex, "orient": lane_orient[key]})
#land_union 总陆地
#lanes_info ：[{id , poly:多边形, entry:入口坐标, exit出口坐标,orient:航向角}，（），...]共12条

# ================= 3. 构建第一层有向图（邻接表 graph[起点] = [(终点, 代价, 边类型)]） =================
graph = defaultdict(list)
CONN_LIMIT_M = 11000.0  # 车道之间允许衔接的最大距离：约 11 公里（对应源码 search_radius=0.1°）

# (1) 车道内部边
for ln in lanes_info:
    d = dist_m(ln["entry"], ln["exit"])
    cost = d * (1.0 - ALPHA)                     # 论文式(28)-(29)：α=0.5 
    graph[ln["entry"]].append((ln["exit"], cost, "E_in"))

# (2) 车道衔接边 E_nex：前一条出口 -> 下一条入口（以及 S->入口、出口->E），按原价 无折扣（不能穿陆地）
for a in lanes_info:
    if dist_m(START, a["entry"]) < CONN_LIMIT_M * 2 and not LineString([START, a["entry"]]).intersects(land_union):
        graph[START].append((a["entry"], dist_m(START, a["entry"]), "E_nex"))
    if dist_m(a["exit"], END) < CONN_LIMIT_M * 2 and not LineString([a["exit"], END]).intersects(land_union):
        graph[a["exit"]].append((END, dist_m(a["exit"], END), "E_nex"))
    for b in lanes_info:
        if a["id"] != b["id"]:
            d = dist_m(a["exit"], b["entry"])
            if d < CONN_LIMIT_M and not LineString([a["exit"], b["entry"]]).intersects(land_union):
                graph[a["exit"]].append((b["entry"], d, "E_nex"))

# (3) 违规直穿边 E_cro：不走车道直接 S -> E，按 (1 + BETA) 算惩罚系数
d_direct = dist_m(START, END)
graph[START].append((END, d_direct * (1.0 + BETA), "E_cro"))


# ================= 4. 20 行标准 A* 算法（零黑盒） =================
def astar_search(start, goal):
    # 优先队列里存：(预估总代价 f, 当前点 cur)
    open_pq = [(dist_m(start, goal), start)]
    g_cost  = {start: 0.0}      # 从起点走到每个点的已花代价 g
    parent  = {start: None}     # 记录“当前点是从哪个点走过来的”，最后用来倒推完整路径

    while open_pq:
        f_cur, cur = heapq.heappop(open_pq)  # 每次挑预估总代价 f 最小的那个点先走
        if cur == goal:                      # 终点：顺着 parent 倒推出整条航线
            path = []
            while cur is not None:
                path.append(cur)
                cur = parent[cur]
            return path[::-1]                # 把倒序翻转成正序：起点 - ... - 终点

        for nxt, edge_w, _ in graph[cur]:
            new_g = g_cost[cur] + edge_w
            if new_g < g_cost.get(nxt, float("inf")):
                g_cost[nxt] = new_g
                f_nxt = new_g + dist_m(nxt, goal) * (1.0 - ALPHA)  # f = g + h
                parent[nxt] = cur
                heapq.heappush(open_pq, (f_nxt, nxt))
    return []


skeleton_path = astar_search(START, END)#类型：list[(经度,纬度),(经度,纬度),...] 

#一段一段量公里数
real_km = sum(dist_m(skeleton_path[i], skeleton_path[i + 1]) for i in range(len(skeleton_path) - 1)) / 1000.0
print(f"第一层 A* 搜索完成。参数 (α={ALPHA}, β={BETA})，骨架点数: {len(skeleton_path)} 个，折线总长: {real_km:.2f} km")

# ================= 5. 画图查看第一层骨架航线 =================
fig, ax = plt.subplots(figsize=(7.5, 9))
for p in lands:
    ax.fill(*p.exterior.xy, color="#ced4da", zorder=1)
for ln in lanes_info:
    ax.fill(*ln["poly"].exterior.xy, facecolor="#e7f5ff", edgecolor="#74c0fc", lw=1.0, zorder=2)
    ax.annotate("", xy=ln["exit"], xytext=ln["entry"],
                arrowprops=dict(arrowstyle="->", color="#adb5bd", lw=1.2), zorder=3)

# 画衔接虚线
for u, edges in graph.items():
    for v, _, etype in edges:
        if etype == "E_nex":
            ax.plot([u[0], v[0]], [u[1], v[1]], color="#8c918f87", ls="--", lw=0.6, zorder=2)

# 高亮画出 A* 搜出来的第一层骨架航线
px = [pt[0] for pt in skeleton_path]
py = [pt[1] for pt in skeleton_path]
ax.plot(px, py, color="#e03131", lw=2.6, marker="o", markersize=5, zorder=5,
        label=f"第一层骨架航线 (α={ALPHA}, β={BETA})")
ax.scatter(*START, c="blue",   s=95,  marker="o", zorder=6, label="起点 S")
ax.scatter(*END,   c="purple", s=115, marker="X", zorder=6, label="终点 E")

ax.set_xlim(BBOX[0], BBOX[2])
ax.set_ylim(BBOX[1], BBOX[3])
ax.set_aspect("equal")
ax.legend(loc="upper right", fontsize=9)
ax.set_title(f"第一层图骨架航线 (长 {real_km:.2f} km，共 {len(skeleton_path)} 点)")
out_png = os.path.join(HERE, f"05_layer1_a{ALPHA}_b{BETA}.png")
fig.savefig(out_png, dpi=150)
print(f" 已保存图片{out_png}")

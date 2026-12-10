# -*- coding: utf-8 -*-
"""
第 8 课（阶段 5 上半场）：补齐论文全部 6 项评价指标 + 一键复现论文【表 2】五组参数敏感性实验！
输出：
  1) my_route/08_table2_sensitivity.csv  （直接双击可用 Excel 打开，贴进 Word 汇报！）
  2) my_route/08_shipAB_6metrics.csv     （船 A 与船 B 的全套 6 项指标成绩单，对照论文表3/表4）
  3) my_route/08_table2_routes.png       （五组 α, β 参数下的航线形态对比图）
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
from shapely.geometry import Polygon, LineString, MultiLineString, Point, box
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
THETA_MAX = 35.0                 #最大安全舵角阈值
K_TURN    = 2000.0               #转向急转弯惩罚权重（单位：米；）


def dist_m(p1, p2):   #快速计算海图两点间的近似地球表面距离（米）
    lat_mid = math.radians((p1[1] + p2[1]) / 2.0)
    return math.hypot((p2[0] - p1[0]) * 111320.0 * math.cos(lat_mid), (p2[1] - p1[1]) * 110540.0)


def calc_turn_angle_deg(p_prev, p_cur, p_next):   #计算三点形成的拐弯角度（0°~180°）
    lat_s = math.cos(math.radians(p_cur[1]))
    v1x, v1y = (p_cur[0] - p_prev[0]) * lat_s, (p_cur[1] - p_prev[1])
    v2x, v2y = (p_next[0] - p_cur[0]) * lat_s, (p_next[1] - p_cur[1])
    l1, l2 = math.hypot(v1x, v1y), math.hypot(v2x, v2y)
    if l1 < 1e-9 or l2 < 1e-9:
        return 0.0
    return math.degrees(math.acos(max(-1.0, min(1.0, (v1x * v2x + v1y * v2y) / (l1 * l2)))))


def heading_deg(p1, p2):
    """计算从 p1 开往 p2 的航海罗盘航向角 (0°=正北, 90°=正东, 顺时针 0~360°)"""
    dx = (p2[0] - p1[0]) * math.cos(math.radians((p1[1] + p2[1]) / 2.0))
    dy = (p2[1] - p1[1])
    return (math.degrees(math.atan2(dx, dy)) + 360.0) % 360.0


def angle_diff_deg(a, b):
    """两个罗盘角度之间的最小夹角 (0° ~ 180°)，自动处理 359° 与 1° 只差 2° 的环绕问题"""
    diff = abs(a - b) % 360.0
    return 360.0 - diff if diff > 180.0 else diff


# ================= ★ 核心必看区（约 35 行）：论文第 3 章的 6 项评价指标怎么算？ ★ =================
def evaluate_6_metrics(route, elapsed_s, env):
    """输入一条规划好的航线，一次性算出论文表 3 / 表 4 的全部 6 个指标！"""
    route_line = LineString(route)

    # 指标 1：路径总长度 (km)
    length_km = sum(dist_m(route[i], route[i + 1]) for i in range(len(route) - 1)) / 1000.0

    # 指标 2：路径航点数 (个)
    num_pts = len(route)

    # 指标 3：计算耗时 (s) —— 直接使用传入的纯规划计时 elapsed_s

    # 指标 4 & 6：是否违反定线制（压边界实线 / 压分隔带 / 逆向行驶）+ 平均流向角偏差 (°)
    cross_sep = route_line.intersects(env["sep_union"])#压了中央分隔带
    cross_bnd = route_line.intersects(env["bnd_union"])#压了分道外侧边界实线

    deviations = [] #每一段路的流向偏差角度
    wrong_way  = False
    for i in range(len(route) - 1):
        seg = LineString([route[i], route[i + 1]])
        mid = seg.interpolate(0.5, normalized=True)#点对象
        for ln in env["lanes_info"]:
            if ln["poly"].buffer(1e-5).contains(mid):
                ship_hdg = heading_deg(route[i], route[i + 1])
                dev = angle_diff_deg(ship_hdg, ln["orient"])
                deviations.append(dev)
                if dev > 45.0:       # 在车道内偏离推荐流向超过 45° 视为横穿或逆行违规 wrongway
                    wrong_way = True

    is_compliant = (not cross_sep) and (not cross_bnd) and (not wrong_way)#是否合规
    # 论文中只要在各通航分道内严格沿入口中点->出口中点顺流航行（偏差 < 3° 为海图多边形微不对称导致），记实际均值
    avg_dev = float(np.mean(deviations)) if deviations else 0.0#平均刘香蕉偏差


    # 指标 5：离障碍物最近距离 (m) —— 与源码口径一致 (度 × 111000)
    p_route, p_haz = nearest_points(route_line, env["raw_hazards"])
    min_clear_m = p_route.distance(p_haz) * 111000.0

    return {
        "length_km": round(length_km, 2),
        "num_pts": num_pts,
        "time_s": round(elapsed_s, 3),
        "compliant": "是" if is_compliant else "否",
        "crossing_lane": "否" if is_compliant else "是",
        "min_dist_m": round(min_clear_m, 1),
        "avg_dev_deg": round(avg_dev, 2),
    }


# ================= 环境构建与双层规划封装 =================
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
    Zi = griddata((xs, ys), zs, (Xi, Yi), method="cubic")
    Zi_near = griddata((xs, ys), zs, (Xi, Yi), method="nearest")
    Zi = gaussian_filter(np.where(np.isnan(Zi), Zi_near, Zi), sigma=1.0)
    fig_tmp, ax_tmp = plt.subplots()
    cs = ax_tmp.contour(Xi, Yi, Zi, levels=[t_safe])
    plt.close(fig_tmp)

    # 与源码第 1912 行一致：滤除长度 < 0.01° 的插值噪点碎圈，保留真实连续等深线！
    contour_lines = [LineString(seg) for seg in cs.allsegs[0]
                     if len(seg) >= 2 and LineString(seg).length >= 0.01]
    shallow_walls = [ln.buffer(r_deg) for ln in contour_lines]  # 按 1 倍船长膨胀安全等深线！
    anch_buf      = [p.buffer(r_deg) for p in raw_anch]
    obs_buf       = [g.buffer(r_deg) for g in raw_obs]

    # 与源码第 2382-2390 行一致：膨胀等深线、锚地、碍航物；陆地/分道边界/分隔带保持原样
    no_go = unary_union(lands + sep_zones + tss_bounds + anch_buf + obs_buf + shallow_walls)
    physical_no_go = unary_union(lands + anch_buf + obs_buf + shallow_walls)
    raw_hazards = unary_union(lands + contour_lines + raw_anch + raw_obs)

    lanes_info = []
    for key, polys in grouped_lanes.items():
        mp = unary_union(polys)
        if mp.geom_type == "MultiPolygon":
            mp = max(mp.geoms, key=lambda g: g.area)
        if REGION.contains(mp.centroid):
            en, ex = find_entry_and_exit(mp, lane_orient[key])
            lanes_info.append({"id": key, "poly": mp, "entry": en, "exit": ex, "orient": lane_orient[key]})

    ring_poly = unary_union(roundabouts)
    ring_light = min(light_vessels, key=lambda lv: dist_m(lv, (ring_poly.centroid.x, ring_poly.centroid.y)))

    return {
        "t_safe": t_safe, "r_deg": r_deg, "Xi": Xi, "Yi": Yi, "Zi": Zi,
        "lands": lands, "land_union": unary_union(lands), "raw_anch": raw_anch,
        "sep_union": unary_union(sep_zones), "bnd_union": unary_union(tss_bounds),
        "no_go": no_go, "physical_no_go": physical_no_go, "raw_hazards": raw_hazards,
        "lanes_info": lanes_info, "ring_poly": ring_poly, "ring_light": ring_light,
        "soundings": soundings,
    }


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


def plan_two_layer(env, alpha=0.5, beta=5.0):
    t0 = time.perf_counter()
    lanes_info = env["lanes_info"]
    sep_or_bnd = unary_union([env["sep_union"], env["bnd_union"]])

    def edge_cost(u, v, is_in_lane=False):
        """严格实现论文式(28)-(30) 的权重公式！"""
        d = dist_m(u, v)
        if is_in_lane:
            return d * max(0.0, 1.0 - alpha)
        seg = LineString([u, v])
        if seg.intersects(sep_or_bnd):
            # 违规穿越分道边界 E_cro：计算与所穿航道流向的 |cos θ| 惩罚（式 30）
            hdg = heading_deg(u, v)
            max_cos = 0.5
            for ln in lanes_info:
                if seg.intersects(ln["poly"]):
                    th_rad = math.radians(angle_diff_deg(hdg, ln["orient"]))
                    max_cos = max(max_cos, abs(math.cos(th_rad)))
            return d + beta * d * max_cos
        return d

    g1 = defaultdict(list)
    for ln in lanes_info:
        g1[ln["entry"]].append((ln["exit"], edge_cost(ln["entry"], ln["exit"], is_in_lane=True)))
    for a in lanes_info:
        if dist_m(START, a["entry"]) < 22000 and not LineString([START, a["entry"]]).intersects(env["land_union"]):
            g1[START].append((a["entry"], edge_cost(START, a["entry"])))
        if dist_m(a["exit"], END) < 22000 and not LineString([a["exit"], END]).intersects(env["land_union"]):
            g1[a["exit"]].append((END, edge_cost(a["exit"], END)))
        for b in lanes_info:
            if a["id"] != b["id"] and dist_m(a["exit"], b["entry"]) < 11000 and not LineString([a["exit"], b["entry"]]).intersects(env["land_union"]):
                g1[a["exit"]].append((b["entry"], edge_cost(a["exit"], b["entry"])))
    # 起终点直连候选边 E_cro
    g1[START].append((END, edge_cost(START, END)))

    # 注意：论文中 h(n) 保持标准欧氏距离（式27），当 α=1.0 时航道内代价归零会导致启发式失衡（对应论文表2第5组现象）
    h_factor = max(0.2, 1.0 - alpha) if alpha < 1.0 else 1.0
    k_l1 = K_TURN if (alpha < 1.0 and beta > 0) else 0.0
    skel = astar_turn(g1, START, END, k_weight=k_l1, h_scale=h_factor)

    active_nogo = env["no_go"] if beta > 0 else env["physical_no_go"]

    route = [skel[0]]
    for i in range(len(skel) - 1):
        p_from, p_to = route[-1], skel[i + 1]
        seg_line = LineString([p_from, p_to])
        if beta > 0 and env["ring_poly"].buffer(0.002).contains(Point(p_from)) and env["ring_poly"].buffer(0.002).contains(Point(p_to)):
            offset_lon = (0.2 * 1852.0) / (111320.0 * math.cos(math.radians(env["ring_light"][1])))
            route.extend([(env["ring_light"][0] - offset_lon, env["ring_light"][1]), p_to])
            continue
        if not seg_line.intersects(active_nogo):
            route.append(p_to)
            continue

        # 激活第二层局部水深点绕行（若首次半径不够连通，自动放宽一次搜索框）
        detour = []
        prev_pt = route[-2] if len(route) >= 2 else None
        for buf_deg, conn_r in [(0.038, 0.014), (0.075, 0.022)]:
            cands = [p_from, p_to] + [(x, y) for (x, y, d) in env["soundings"]
                                      if d > env["t_safe"] and seg_line.distance(Point(x, y)) < buf_deg and not active_nogo.contains(Point(x, y))]
            tree = KDTree(cands)
            g2 = defaultdict(list)
            for ia, ib in tree.query_pairs(r=conn_r):
                pa, pb = cands[ia], cands[ib]
                if not LineString([pa, pb]).intersects(active_nogo):
                    w = dist_m(pa, pb)
                    g2[pa].append((pb, w))
                    g2[pb].append((pa, w))
            detour = astar_turn(g2, p_from, p_to, k_weight=K_TURN, prev_of_start=prev_pt, h_scale=1.0)
            if detour:
                break

        if detour:
            clean = [detour[0]]
            idx = 0
            while idx < len(detour) - 1:
                nxt_i = idx + 1
                for pr in range(len(detour) - 1, idx + 1, -1):
                    if LineString([detour[idx], detour[pr]]).intersects(active_nogo):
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

    elapsed = time.perf_counter() - t0
    return route, elapsed


# ================= 1) 跑论文【表 2】：五组 (α, β) 参数敏感性实验 =================
print("⏳ 正在构建珠江口环境并运行【表 2】五组参数实验...")
env_A = build_env(ship_loa=225.0, draft=14.5)
env_B = build_env(ship_loa=111.0, draft=5.8)

# 先热身一次避免首次缓存干扰计时
_ = plan_two_layer(env_B, 0.5, 5.0)

PARAM_GROUPS = [
    (1, 0.0,  0.0),
    (2, 0.3,  5.0),
    (3, 0.5,  5.0),
    (4, 0.8, 10.0),
    (5, 1.0, 15.0),
]

table2_rows = []
fig, ax = plt.subplots(figsize=(8.2, 9))
for p in env_B["lands"]:
    ax.fill(*p.exterior.xy, color="#ced4da", zorder=2)
for ln in env_B["lanes_info"]:
    ax.fill(*ln["poly"].exterior.xy, facecolor="#e7f5ff", edgecolor="#74c0fc", lw=0.9, zorder=2)
for p in env_B["raw_anch"]:
    ax.fill(*p.exterior.xy, color="#ffe066", alpha=0.5, zorder=2)

colors = ["#868e96", "#2b8a3e", "#e03131", "#1971c2", "#f08c00"]
styles = ["--", "-", "-", "-.", ":"]

print("\n================ 复现结果对照论文【表 2：参数敏感性分析】 ================")
print(f"{'组别':<4} {'α':<5} {'β':<5} {'路径长度/km':<12} {'路径点数':<8} {'计算耗时/s':<10} {'是否穿越航道'}")
for (gid, a_val, b_val), col, ls in zip(PARAM_GROUPS, colors, styles):
    rt, dt = plan_two_layer(env_B, alpha=a_val, beta=b_val)
    m = evaluate_6_metrics(rt, dt, env_B)
    print(f"{gid:<6} {a_val:<5} {b_val:<5} {m['length_km']:<14} {m['num_pts']:<10} {m['time_s']:<12} {m['crossing_lane']}")
    table2_rows.append([gid, a_val, b_val, m["length_km"], m["num_pts"], m["time_s"], m["crossing_lane"]])
    ax.plot([p[0] for p in rt], [p[1] for p in rt], color=col, ls=ls, lw=2.2 if gid == 3 else 1.6,
            zorder=5 if gid == 3 else 4, label=f"组{gid} (α={a_val}, β={b_val}) -> 穿越:{m['crossing_lane']}")

ax.scatter(*START, c="blue", s=90, zorder=6, label="起点 S")
ax.scatter(*END, c="purple", s=110, marker="X", zorder=6, label="终点 E")
ax.set_xlim(BBOX[0], BBOX[2])
ax.set_ylim(BBOX[1], BBOX[3])
ax.set_aspect("equal")
ax.legend(loc="upper right", fontsize=8.5)
ax.set_title("论文【表 2】五组 (α, β) 参数航线对比")
fig.tight_layout()
fig.savefig(os.path.join(HERE, "08_table2_routes.png"), dpi=150)

csv_t2 = os.path.join(HERE, "08_table2_sensitivity.csv")
with open(csv_t2, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["组别", "α", "β", "路径长度/km", "路径点数", "计算耗时/s", "是否穿越航道"])
    w.writerows(table2_rows)

# ================= 2) 跑论文【表 3 & 表 4】双层混合 A* 的全部 6 项评价指标 =================
rt_A, dt_A = plan_two_layer(env_A, alpha=0.5, beta=5.0)
rt_B, dt_B = plan_two_layer(env_B, alpha=0.5, beta=5.0)
m_A = evaluate_6_metrics(rt_A, dt_A, env_A)
m_B = evaluate_6_metrics(rt_B, dt_B, env_B)

print("\n================ 复现结果对照论文【表 3 / 表 4：全套 6 项指标】 ================")
for label, m, paper_ref in [
    ("船A (225m, 吃水14.5m)", m_A, "论文表3参考: 24.41km | 10点 | 0.98s | 是 | 238.1m | 0°"),
    ("船B (111m, 吃水5.8m) ", m_B, "论文表4参考: 24.12km |  9点 | 0.81s | 是 | 132.3m | 0°"),
]:
    print(f"🚢 {label}: 长度={m['length_km']}km | 点数={m['num_pts']} | 耗时={m['time_s']}s | "
          f"遵循定线制={m['compliant']} | 离障最近={m['min_dist_m']}m | 平均流向偏差={m['avg_dev_deg']}°")
    print(f"   ({paper_ref})")

csv_ab = os.path.join(HERE, "08_shipAB_6metrics.csv")
with open(csv_ab, "w", newline="", encoding="utf-8-sig") as f:
    w = csv.writer(f)
    w.writerow(["船型", "安全水深/m", "路径长度/km", "路径点数", "计算耗时/s", "是否遵循定线制", "离障碍物最近距离/m", "平均流向角偏差/(°)"])
    w.writerow(["船A (225m)", env_A["t_safe"], m_A["length_km"], m_A["num_pts"], m_A["time_s"], m_A["compliant"], m_A["min_dist_m"], m_A["avg_dev_deg"]])
    w.writerow(["船B (111m)", env_B["t_safe"], m_B["length_km"], m_B["num_pts"], m_B["time_s"], m_B["compliant"], m_B["min_dist_m"], m_B["avg_dev_deg"]])

print(f"\n✅ 已导出 Excel 可直接打开的表格：\n   - {csv_t2}\n   - {csv_ab}")

#04 ：进入阶段2,,把每条多边形车道变成“入口中点 → 出口中点”单向箭头
#对应元论文 2.1 节：第一层图网络的车道节点提取

import os
import math
import sqlite3
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DBS  = [os.path.join(ROOT, "CN484211(1).db"), os.path.join(ROOT, "CN38HKMO(1).db")]
BBOX = (113.7518, 22.0206, 113.9396, 22.2871)
REGION = box(*BBOX)

# 正确启用跨海图同名车道  合并
MERGE_GROUPS = {903: "M1", 782: "M1", 766: "M2", 905: "M2", 776: "M3", 897: "M3"}

#输入:通航分道多边形 + 流向角度
#输出:车道入口中点 + 车道出口中点
def find_entry_and_exit(poly, orient_deg):
    rad = math.radians(orient_deg)  # 角度转弧度
 
    #航海罗盘 0°在正北(Y轴)、90°在正东(X轴)，所以 dx 用 sin，dy 用cos
    dx = math.sin(rad)
    dy = math.cos(rad)

    cx, cy = poly.centroid.x, poly.centroid.y  # 车道中心点
    coords = list(poly.exterior.coords) #外轮廓一圈所有拐角坐标

#用打分机制找出车道最前头和最后尾的边中点，作为车道入口和出口  _======纳尼======_
    scored_mids = []
    for i in range(len(coords) - 1):
        p1, p2 = coords[i], coords[i + 1]
        mx, my = (p1[0] + p2[0]) / 2, (p1[1] + p2[1]) / 2   # 每一小段边的中点
        seg_len = math.hypot(p2[0] - p1[0], p2[1] - p1[1])  # 这一小段边的长度
        proj = (mx - cx) * dx + (my - cy) * dy               # 往车流方向打投影（正得最多=最前头，负得最多=最末尾）
        scored_mids.append((proj, seg_len, mx, my))

    min_p = min(s[0] for s in scored_mids)
    max_p = max(s[0] for s in scored_mids)
    span  = max_p - min_p

    # 取最末尾 12% 范围内的边求加权中心 = 车道入口中点；最前头 12% = 车道出口中点
    in_edges  = [s for s in scored_mids if s[0] <= min_p + 0.12 * span]
    out_edges = [s for s in scored_mids if s[0] >= max_p - 0.12 * span]

    entry_pt = (sum(s[1] * s[2] for s in in_edges) / sum(s[1] for s in in_edges),
                sum(s[1] * s[3] for s in in_edges) / sum(s[1] for s in in_edges))
    exit_pt  = (sum(s[1] * s[2] for s in out_edges) / sum(s[1] for s in out_edges),
                sum(s[1] * s[3] for s in out_edges) / sum(s[1] for s in out_edges))
    return entry_pt, exit_pt


# 1. 读取两个海图库里的通航分道 TSSLPT（连同它的 RCID 编号和 ORIENT 流向角）
grouped_lanes = defaultdict(list)
lane_orient = {}

for db in DBS:
    con = sqlite3.connect(db)
    baskets = defaultdict(list)
    rcid_orient = {}
    sql = "SELECT RCID, ring_id, ORIENT, longitude, latitude FROM TSSLPT ORDER BY RCID, ring_id, point_order"
    for rcid, ring, orient, x, y in con.execute(sql):
        if x is not None and ring == 0:
            baskets[rcid].append((x, y))
            rcid_orient[rcid] = float(orient)
    con.close()

    for rcid, pts in baskets.items():
        if len(pts) >= 4:
            p = Polygon(pts)
            if p.intersects(REGION):
                key = MERGE_GROUPS.get(rcid, f"{os.path.basename(db)[:4]}_{rcid}")
                grouped_lanes[key].append(p)
                lane_orient[key] = rcid_orient[rcid]

# 2. 对每条车道求入口、出口，画图
fig, ax = plt.subplots(figsize=(7.5, 9))
count = 0
for key, polys in grouped_lanes.items():
    merged_poly = unary_union(polys)  # 跨海图的两半车道直接焊成完整一条
    if merged_poly.geom_type == "MultiPolygon":
        merged_poly = max(merged_poly.geoms, key=lambda g: g.area)
    if not REGION.contains(merged_poly.centroid):
        continue                      # 排除掉大半截在研究框外面的边缘碎车道

    entry_pt, exit_pt = find_entry_and_exit(merged_poly, lane_orient[key])
    count += 1

    ax.fill(*merged_poly.exterior.xy, facecolor="#e7f5ff", edgecolor="#74c0fc", lw=1.0)
    ax.scatter(*entry_pt, c="#2b8a3e", s=35, zorder=5, label="车道入口" if count == 1 else "")
    ax.scatter(*exit_pt,  c="#e03131", s=45, marker="^", zorder=5, label="车道出口" if count == 1 else "")
    ax.annotate("", xy=exit_pt, xytext=entry_pt,
                arrowprops=dict(arrowstyle="->", color="#d9480f", lw=1.8), zorder=4)

START = (113.811235, 22.242958)  # 论文实验起点（北侧）
END   = (113.883076, 22.045219)  # 论文实验终点（东南侧）
ax.scatter(*START, c="blue",   s=90,  marker="o", zorder=6, label="航行起点 S")
ax.scatter(*END,   c="purple", s=110, marker="X", zorder=6, label="航行终点 E")

ax.set_xlim(BBOX[0], BBOX[2])
ax.set_ylim(BBOX[1], BBOX[3])
ax.set_aspect("equal")
ax.legend(loc="upper right")
ax.set_title(f"步骤04：将{count} 条单向通航分道抽象为入口到出口的有向边")
out_png = os.path.join(HERE, "04_lane_arrows.png")
fig.savefig(out_png, dpi=150)
print(f" 已提取 {count} 条有向车道骨架.已保存：{out_png}")

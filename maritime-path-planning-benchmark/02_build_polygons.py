# -*- coding: utf-8 -*-
"""
第 2 课：按 geom_id 分篮子，把散装坐标点拼成 Shapely 多边形（车道 + 禁区）
"""
import os
import sqlite3
from collections import defaultdict
import matplotlib.pyplot as plt
from shapely.geometry import Polygon

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DB_WEST = os.path.join(ROOT, "CN484211(1).db")

#函数：把任意一张面要素表，按 geom_id 分组捏成 Polygon 多边形列表
def load_polygons(con, table_name):
   
    # 1. 分拣篮子：每个 (geom_id, ring_id) 自动给一个空列表 [] 装坐标点
    baskets = defaultdict(list)
    sql = f"SELECT geom_id, ring_id, longitude, latitude FROM {table_name} ORDER BY geom_id, ring_id, point_order"
    for gid, ring, lon, lat in con.execute(sql):
        if lon is not None and lat is not None:
            baskets[(gid, ring)].append((lon, lat))

    polys = []
    for (gid, ring), pts in baskets.items():
        if ring == 0 and len(pts) >= 4:
            polys.append(Polygon(pts))
    return polys


con = sqlite3.connect(DB_WEST)
lanes = load_polygons(con, "TSSLPT")       # 读取全部通航分道（单向车道）

sep_zones = load_polygons(con, "TSEZNE")#分隔带
anchorages = load_polygons(con, "ACHARE")#锚地

from shapely.geometry import Point

r_deg = 111.0 / 111000.0  # 1倍船长(111米) 换算成经纬度度数
hazard_circles = []
for table in ("UWTROC", "WRECKS"):
    for (lon, lat) in con.execute(f"SELECT longitude, latitude FROM {table} WHERE longitude IS NOT NULL"):
        hazard_circles.append(Point(lon, lat).buffer(r_deg))  # 点 → 圆形多边形！
print("暗礁+沉船圆形禁区:", len(hazard_circles), "个")



con.close()
print(f"通航分道: {len(lanes)} 个 | 分隔带: {len(sep_zones)} 个 | 锚地: {len(anchorages)} 个")

# 画出来看看整体格局
fig, ax = plt.subplots(figsize=(7, 8))
for p in lanes:
    x, y = p.exterior.xy
    ax.fill(x, y, facecolor="#cfe8fc", edgecolor="#1c7ed6", lw=1.2)

for p in sep_zones:
    x, y = p.exterior.xy
    ax.fill(x, y, facecolor="#ffa8a8", edgecolor="#e03131", lw=1.0)  # 分隔带涂浅红

for p in anchorages:
    x, y = p.exterior.xy
    ax.fill(x, y, facecolor="#ffe066", edgecolor="#f08c00", lw=1.0, alpha=0.6)  # 锚地涂浅黄

ax.set_aspect("equal")
ax.set_title("西库：车道(蓝) + 分隔带(红) + 锚地(黄)")

from shapely.geometry import LineString
from shapely.ops import unary_union

no_go = unary_union(sep_zones + anchorages + hazard_circles)  # 把分隔带和锚地和暗礁沉船焊成一块“总禁区”
for c in hazard_circles:
    ax.fill(*c.exterior.xy, color="purple")  # 把这些半径111米的小圆饼涂成紫色# 顺着1车走的一条线

ax.legend()

fig.savefig(os.path.join(HERE, "02_zones.png"), dpi=150)
print("✅ 已保存图片：my_route/02_zones.png")


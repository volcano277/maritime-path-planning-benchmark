#03:阶段 1 ,环境要素：全要素 + 安全等深线 + 完整不可航总禁区与可航区域,体现到图上
import os
import sqlite3
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.interpolate import griddata
from shapely.geometry import Polygon, LineString, Point, box
from shapely.ops import unary_union

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei"]
plt.rcParams["axes.unicode_minus"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DBS  = [os.path.join(ROOT, "CN484211(1).db"), os.path.join(ROOT, "CN38HKMO(1).db")]
BBOX = (113.7518, 22.0206, 113.9396, 22.2871)  # (西经, 南纬, 东经, 北纬)  # 取两库交集的矩形范围

# ================= 1. 船舶参数配置（船B vs 船A） =================
SHIP_NAME = "船B"              # 船B=111米，船A=225米
SHIP_LOA  = 111.0              # 船长(m)：船B=111.0，船A=225.0
DRAFT     = 5.8                # 吃水(m)：船B=5.8，  船A=14.5

T_SAFE = round(DRAFT * 1.1, 2) # 安全水深 = 吃水 × 1.1（船B为 6.38m，船A为 15.95m）
R_DEG  = SHIP_LOA / 111000.0   # 1倍船长安全半径（换算为经纬度）


def has_table(con, name):
    """防报错小工具：先查数据库里有没有这张表（比如东库就没有灯船 LITVES 表！）"""
    return con.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name=?", (name,)).fetchone() is not None


def load_polygons(con, table):
    baskets = defaultdict(list)
    for gid, ring, x, y in con.execute(
            f"SELECT geom_id, ring_id, longitude, latitude FROM {table} ORDER BY geom_id, ring_id, point_order"):
        if x is not None and y is not None:
            baskets[(gid, ring)].append((x, y))
    return [Polygon(pts) for (gid, ring), pts in baskets.items() if ring == 0 and len(pts) >= 4]


def load_lines(con, table):
    baskets = defaultdict(list)
    for gid, ring, x, y in con.execute(
            f"SELECT geom_id, ring_id, longitude, latitude FROM {table} ORDER BY geom_id, ring_id, point_order"):
        if x is not None and y is not None:
            baskets[(gid, ring)].append((x, y))
    return [LineString(pts) for pts in baskets.values() if len(pts) >= 2]


# ================= 2. 分三类读取全部核心要素 =================
# 类型1（禁区要素,no_go）：陆地、分隔带、分道实线边界、锚地、碍航物(障碍/暗礁/沉船)
lands, sep_zones, tss_bounds, anchorages, hazard_obs = [], [], [], [], []
# 类型2（通行引导要素）：单向车道、环形道圆盘、灯船、水深点
lanes, roundabouts, light_vessels, soundings = [], [], [], []
#类型3(背景要素): 主要是浮标(BOYLAT/BOYCAR),立标(BCNLAT),灯标(LIGHTS),水深色带(DAPARE)不参与路径搜索计算,所以本文件未提及
for db in DBS:
    con = sqlite3.connect(db)
    lands       += load_polygons(con, "LNDARE")   # 陆地（图上灰色块）
    sep_zones   += load_polygons(con, "TSEZNE")   # 中央分隔带
    tss_bounds  += load_lines(con, "TSSBND")      # 车道外侧实线边界（禁止半路横穿压线）
    anchorages  += load_polygons(con, "ACHARE")   # 锚地
    lanes       += load_polygons(con, "TSSLPT")   # 单向车道
    roundabouts += load_polygons(con, "TSSRON")   # 环形道圆盘（环岛）

    # 碍航物：OBSTRN 里既有面也有点，加上暗礁 UWTROC、沉船 WRECKS，统一往外膨胀 1 倍船长
    hazard_obs += [p.buffer(R_DEG) for p in load_polygons(con, "OBSTRN")]
    for tab in ("OBSTRN", "UWTROC", "WRECKS"):
        for (x, y) in con.execute(f"SELECT longitude, latitude FROM {tab} WHERE longitude IS NOT NULL"):
            if BBOX[0] <= x <= BBOX[2] and BBOX[1] <= y <= BBOX[3]:
                hazard_obs.append(Point(x, y).buffer(R_DEG))

    # 灯船 LITVES 
    """（注意：东库没有这张表，必须先用 has_table 判断！）"""
    if has_table(con, "LITVES"):
        for (x, y) in con.execute("SELECT longitude, latitude FROM LITVES WHERE longitude IS NOT NULL"):
            light_vessels.append(Point(x, y))

    # 水深点 SOUNDG
    for (x, y, d) in con.execute("SELECT longitude, latitude, DEPTH FROM SOUNDG WHERE DEPTH IS NOT NULL"):
        if BBOX[0] <= x <= BBOX[2] and BBOX[1] <= y <= BBOX[3]:
            soundings.append((x, y, float(d)))
    con.close()

# ================= 3. 水深点插值成连续水深场，做出安全等深线 =================
xs = np.array([p[0] for p in soundings])
ys = np.array([p[1] for p in soundings])
zs = np.array([p[2] for p in soundings])

xi = np.linspace(BBOX[0], BBOX[2], 200)
yi = np.linspace(BBOX[1], BBOX[3], 200)
Xi, Yi = np.meshgrid(xi, yi)
Zi = griddata((xs, ys), zs, (Xi, Yi), method="cubic")

fig_tmp, ax_tmp = plt.subplots()
cs = ax_tmp.contour(Xi, Yi, Zi, levels=[T_SAFE])
plt.close(fig_tmp)

shallow_walls = [LineString(seg).buffer(max(R_DEG, 0.0004))
                 for seg in cs.allsegs[0] if len(seg) >= 2]#等深线两侧留一倍船长

# ================= 4. 最终不可航总禁区 =================
no_go = unary_union(lands + sep_zones + tss_bounds + anchorages + hazard_obs + shallow_walls)

print(f" [{SHIP_NAME}] 安全水深={T_SAFE}m | 陆地={len(lands)} | 环岛={len(roundabouts)} | 灯船={len(light_vessels)}艘 | 等深线护栏={len(shallow_walls)}段")

from matplotlib.patches import Patch
from matplotlib.lines import Line2D

# ================= 5. 出图 =================
fig, ax = plt.subplots(figsize=(9.2, 9))
ax.contourf(Xi, Yi, Zi, levels=[-50, T_SAFE, 100], colors=["#ffd8a8", "#e7f5ff"], alpha=0.8)
ax.contour(Xi, Yi, Zi, levels=[T_SAFE], colors="#d9480f", linewidths=1.0)

for p in lands:
    ax.fill(*p.exterior.xy, color="#adb5bd", zorder=3)
for g in roundabouts:
    ax.fill(*g.exterior.xy, color="#fcc2d7", alpha=0.45, zorder=3)       # 环形道涂淡粉色
for p in lanes:
    ax.fill(*p.exterior.xy, facecolor="none", edgecolor="#1971c2", lw=1.1, zorder=4)
for ln in tss_bounds:
    ax.plot(*ln.xy, color="#1971c2", ls="--", lw=1.0, zorder=4)          # 分道边界虚线
for p in sep_zones:
    ax.fill(*p.exterior.xy, color="#fa5252", alpha=0.7, zorder=4)
for p in anchorages:
    ax.fill(*p.exterior.xy, color="#fcc419", alpha=0.5, zorder=4)
for obs in hazard_obs:
    if hasattr(obs, "exterior"):
        ax.fill(*obs.exterior.xy, color="#7950f2", alpha=0.75, zorder=5) # 膨胀后的碍航物禁区
for lv in light_vessels:
    ax.scatter(lv.x, lv.y, s=120, c="gold", edgecolors="black", marker="*", zorder=6)

"""手工制作干净的图例样本卡（避免在 for 循环里加 label 导致重复刷出几百条同名图例！）"""
legend_items = [
    Patch(facecolor="#e7f5ff", edgecolor="none", label=f"深水可航区 (≥{T_SAFE}m)"),
    Patch(facecolor="#ffd8a8", edgecolor="#d9480f", label=f"浅滩禁航区 (<{T_SAFE}m)"),
    Patch(facecolor="#adb5bd", edgecolor="none", label="陆地与岛屿 (LNDARE)"),
    Patch(facecolor="none", edgecolor="#1971c2", lw=1.2, label="通航分道 (TSSLPT)"),
    Line2D([0], [0], color="#1971c2", ls="--", lw=1.2, label="分道边界线 (TSSBND)"),
    Patch(facecolor="#fa5252", alpha=0.7, label="中央分隔带 (TSEZNE)"),
    Patch(facecolor="#fcc2d7", alpha=0.6, label="环形道/环岛 (TSSRON)"),
    Patch(facecolor="#fcc419", alpha=0.6, label="锚地禁区 (ACHARE)"),
    Patch(facecolor="#7950f2", alpha=0.75, label="碍航物安全圈 (1倍船长)"),
    Line2D([0], [0], marker="*", color="w", markerfacecolor="gold",
           markeredgecolor="black", markersize=11, label="灯船基准点 (LITVES)"),
]
ax.legend(handles=legend_items, loc="upper left", bbox_to_anchor=(1.02, 1.0), fontsize=8.5, frameon=True)

ax.set_xlim(BBOX[0], BBOX[2])
ax.set_ylim(BBOX[1], BBOX[3])
ax.set_aspect("equal")
ax.set_title(f"阶段1全要素：{SHIP_NAME} (安全水深 {T_SAFE}m)")
fig.tight_layout()
out_png = os.path.join(HERE, f"03_env_{SHIP_NAME}.png")
fig.savefig(out_png, dpi=150)
print(f" 出图{out_png}")

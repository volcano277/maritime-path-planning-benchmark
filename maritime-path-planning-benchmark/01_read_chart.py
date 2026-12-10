
"""
01：验证运行环境 + 打开电子海图数据库
"""
import os
import sqlite3
import numpy as np
import shapely
import matplotlib

# 1. 定位两个海图文件的路径（__file__ 代表当前这个 py 文件自己所在的位置）
HERE = os.path.dirname(os.path.abspath(__file__))  
ROOT = os.path.dirname(HERE)                        

DB_WEST = os.path.join(ROOT, "CN484211(1).db")      # 西库（珠江口主航道 + 环形道 + 灯船）
DB_EAST = os.path.join(ROOT, "CN38HKMO(1).db")      # 东库（东侧水域 + 港澳岸线）
#os模块作用：此代码放到哪台电脑里运行都不会报错

# 2. 依次连接两个数据库，查询里面各有多少张“海图要素表”
for name, db_path in [("西库 CN484211", DB_WEST), ("东库 CN38HKMO", DB_EAST)]:
    con = sqlite3.connect(db_path)  # 打开数据库（就像打开一个存满表格的 Excel 文件）
    tables = [row[0] for row in con.execute("SELECT name FROM sqlite_master WHERE type='table'")]
    print(f"📂 {name} 已打开。里面一共有 {len(tables)} 张海图要素表。")
    con.close()                     # 用完随手关上

# === 查看表里长什么样 ===

con = sqlite3.connect(DB_WEST)
rows = con.execute("SELECT geom_id, ring_id, point_order, ORIENT, longitude, latitude FROM TSSLPT LIMIT 10").fetchall()
for r in rows:
    print(r)
con.close()

import matplotlib.pyplot as plt
plt.rcParams["font.sans-serif"] = ["Microsoft YaHei"]  # 解决 matplotlib 默认不认识中文（会显示成方框）的问题

xs = [r[4] for r in rows]  
ys = [r[5] for r in rows]  

plt.plot(xs, ys, color="blue")          # 按 point_order 顺序连成蓝线
plt.scatter(xs, ys, color="red", s=20)  # 把每个顶点标成红圆点
plt.axis("equal")                       # 锁定横纵比例 1:1，防止车道被拉伸变形
plt.title("1号通航分道 (ORIENT=335°)")
plt.savefig(os.path.join(HERE, "lane_1.png"), dpi=150)
print("图片已生成 。 名为 lane_1.png")
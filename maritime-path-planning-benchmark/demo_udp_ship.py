# -*- coding: utf-8 -*-
"""
OpenCPN 实时联动演示：用 UDP 对讲机把 Python 里的船开上 OpenCPN 电子海图！
运行后，在 OpenCPN 地图上缩放至珠江口/港澳（CN3HONGK / CN3MACAO），就会看到一艘小红船顺着航道自动航行！
"""
import socket
import time
import math

# 对讲机频道配置（必须和 OpenCPN 里设的一模一样）
UDP_IP   = "127.0.0.1"   # 本机地址
UDP_PORT = 10110         # 频道号（端口号）

# 之前我们规划出来的珠江口南下航线关键点（经度, 纬度）
WAYPOINTS = [
    (113.8112, 22.2430),
    (113.8150, 22.2200),
    (113.8200, 22.1980),
    (113.8240, 22.1810),  # 绕过环岛灯船西侧
    (113.8330, 22.1630),
    (113.8450, 22.1380),
    (113.8450, 22.1060),
    (113.8580, 22.0600),
    (113.8831, 22.0452),
]


def to_nmea_coord(deg_val, is_lat=True):
    """把十进制经纬度（如 22.2430）转成航海电报格式（度分：2214.5800）"""
    deg = int(abs(deg_val))
    mins = (abs(deg_val) - deg) * 60.0
    return f"{deg:02d}{mins:07.4f}" if is_lat else f"{deg:03d}{mins:07.4f}"


def make_nmea(body):
    """给航海电报加上国际标准的异或校验码（否则 OpenCPN 会拒收！）"""
    cs = 0
    for ch in body:
        cs ^= ord(ch)
    return f"${body}*{cs:02X}\r\n".encode("ascii")


def calc_heading(p1, p2):
    """算从 p1 开向 p2 的真航向角（0°正北，顺时针）"""
    dx = (p2[0] - p1[0]) * math.cos(math.radians(p1[1]))
    dy = p2[1] - p1[1]
    return (math.degrees(math.atan2(dx, dy)) + 360.0) % 360.0


def main():
    sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)  # 打开 UDP 对讲机！
    print(f"📡 UDP 对讲机已开启！正在向 {UDP_IP}:{UDP_PORT} 发送本船位置...")
    print("💡 按 Ctrl+C 可随时停止演示。\n")

    # 把航线细分加密，让小船在海图上丝滑移动
    steps_per_seg = 15
    for i in range(len(WAYPOINTS) - 1):
        p1, p2 = WAYPOINTS[i], WAYPOINTS[i + 1]
        cog = calc_heading(p1, p2)
        for s in range(steps_per_seg):
            t = s / steps_per_seg
            lon = p1[0] + (p2[0] - p1[0]) * t
            lat = p1[1] + (p2[1] - p1[1]) * t

            utc = time.strftime("%H%M%S", time.gmtime())
            date = time.strftime("%d%m%y", time.gmtime())
            rmc_body = f"GPRMC,{utc},A,{to_nmea_coord(lat, True)},N,{to_nmea_coord(lon, False)},E,12.0,{cog:.1f},{date},,,A"
            hdt_body = f"HEHDT,{cog:.1f},T"

            sock.sendto(make_nmea(rmc_body), (UDP_IP, UDP_PORT))
            sock.sendto(make_nmea(hdt_body), (UDP_IP, UDP_PORT))
            print(f"🚢 喊话成功 -> 经度 {lon:.4f}°E, 纬度 {lat:.4f}°N | 航向 {cog:.1f}° | 航速 12.0 节")
            time.sleep(0.4)  # 每 0.4 秒喊一嗓子！

    print("\n✅ 演示航行到达终点！重新点运行可再开一趟。")


if __name__ == "__main__":
    main()

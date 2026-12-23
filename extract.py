import re
import sys

def extract_timetime(txt_path, mode="round"):
    """
    mode:
        "round"  四舍五入
        "floor"  直接取整数部分
        "raw"    保留原始小数
    """

    with open(txt_path, "r", encoding="utf-8") as f:
        content = f.read()

    # 提取所有 timeTime 后面的数字
    times = re.findall(r"timeTime\s*:\s*([\d.]+)", content)

    if not times:
        print("没有找到 timeTime")
        return

    times = [float(t) for t in times]

    if mode == "round":
        values = [round(t) for t in times]
        total = round(sum(times))
        result = " & ".join(f"{v}s" for v in values)
        result += f" & {total}s"

    elif mode == "floor":
        values = [int(t) for t in times]
        total = int(sum(times))
        result = " & ".join(f"{v}s" for v in values)
        result += f" & {total}s"

    elif mode == "raw":
        result = " & ".join(f"{t}s" for t in times)
        result += f" & {sum(times)}s"

    else:
        raise ValueError("mode 只能是 round、floor 或 raw")

    print(result)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("用法: python extract_timetime.py 文件名.txt [round|floor|raw]")
        sys.exit(1)

    txt_path = sys.argv[1]
    mode = sys.argv[2] if len(sys.argv) >= 3 else "round"

    extract_timetime(txt_path, mode)
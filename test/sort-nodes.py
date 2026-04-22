import re

def compress_nodes(node_str):
    nodes = node_str.split(',')
    
    prefix = None
    nums = []
    
    # 解析前缀和数字
    for n in nodes:
        m = re.match(r'([a-zA-Z]+)(\d+)', n.strip())
        if not m:
            continue
        p, num = m.groups()
        if prefix is None:
            prefix = p
        nums.append(int(num))
    
    nums = sorted(set(nums))
    
    # 合并连续区间
    ranges = []
    start = nums[0]
    prev = nums[0]
    
    for x in nums[1:]:
        if x == prev + 1:
            prev = x
        else:
            if start == prev:
                ranges.append(f"{start:05d}")
            else:
                ranges.append(f"{start:05d}-{prev:05d}")
            start = prev = x
    
    # 最后一段
    if start == prev:
        ranges.append(f"{start:05d}")
    else:
        ranges.append(f"{start:05d}-{prev:05d}")
    
    return f"{prefix}[{','.join(ranges)}]"


# 示例
s = "cn01331,cn01328,cn10671,cn10596,cn10338,cn10664,cn10588,cn10670,cn22000"
print(compress_nodes(s))
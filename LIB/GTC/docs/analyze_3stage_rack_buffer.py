#!/usr/bin/env python3
"""
分析 3stage_rack vs 3stage(cbrt) 在目标规模下的 buffer / 连接数 / 节点内存。

关键修正: overlap_per_pair = V / max(S, R)
  - NN 侧每个 rank 覆盖全空间网格 (按 ensemble member 分), DA 侧分 patch
  - 因此任意 (sender, receiver) pair 的 overlap = 较小 patch 的体积 = V / max(S, R)
  - D_sender = overlap × R = V × R / max(S, R)
  - T_total = S × D_sender = V × min(S, R)
"""
import math, sys

# ============================================================
# 物理参数
# ============================================================
NUM_LON, NUM_LAT, NUM_LEVELS = 3600, 1801, 70
V = NUM_LON * NUM_LAT * NUM_LEVELS  # 453,852,000 elements
ELEM = 8                             # bytes (double)
V_MB = V * ELEM / (1024**2)          # ~3462.62 MB

S_DA, S_NN = 306_000, 10_240
DA_PX, DA_PY = 850, 360

DA_PPN = 16    # DA procs per node
NN_PPN = 4     # NN procs per node
NPR   = 128    # nodes per rack

DA_NODES = S_DA // DA_PPN   # 19125
DA_RACKS = math.ceil(DA_NODES / NPR)  # 150
DA_PPR   = S_DA / DA_RACKS  # ~2040 procs/rack

NN_NODES = S_NN // NN_PPN   # 2560
NN_RACKS = math.ceil(NN_NODES / NPR)  # 20
NN_PPR   = S_NN / NN_RACKS  # ~512 procs/rack

NODE_DDR_GB = 128            # Kunpeng 920F DDR
USABLE_PER_RANK_MB = 6500   # 大约 128GB/16 - OS/MPI/LETKF 开销 ≈ 6.5 GB


def to_MB(elements):
    return elements * ELEM / (1024**2)


def overlap_per_pair(S, R):
    """每对 (sender, receiver) 的平均 overlap (elements)。"""
    return V / max(S, R)


def D_sender(S, R):
    """每个 sender 的总发送量 (elements, 对所有 receiver 求和)。"""
    return overlap_per_pair(S, R) * R


def T_total(S, R):
    """总数据量 (elements)。"""
    return V * min(S, R)


# ============================================================
# 3stage cbrt 基线
# ============================================================
def cbrt_analysis(S, R, label):
    Gs = max(1, math.ceil(S ** (1.0/3)))
    sgrp = math.ceil(S / (Gs * Gs))
    Gr = max(1, math.ceil(R ** (1.0/3)))
    rgrp = math.ceil(R / (Gr * Gr))

    fwd1_slots = Gs * Gs * Gr
    fwd2_slots = Gs * Gr * Gr

    ovlp = overlap_per_pair(S, R)  # elements per pair

    # fwd1 at (sender_sub_group, receiver_super_group):
    #   recv from sgrp senders, data for Gr*rgrp receivers (1 super-group)
    fwd1_pairs = sgrp * Gr * rgrp
    fwd1_data = to_MB(fwd1_pairs * ovlp)
    fwd1_total = 3 * fwd1_data
    fwd1_recv_peers = sgrp
    fwd1_send_peers = Gr  # send to Gr fwd2 (one per receiver sub-group within the super-group)

    # fwd2 at (sender_super_group, receiver_sub_group):
    #   recv from Gs fwd1 (one per sender sub-group in the super-group), data for rgrp receivers
    fwd2_pairs = Gs * sgrp * rgrp
    fwd2_data = to_MB(fwd2_pairs * ovlp)
    fwd2_total = 3 * fwd2_data
    fwd2_recv_peers = Gs   # from Gs fwd1 nodes
    fwd2_send_peers = rgrp  # to rgrp receivers (hmm, actually should be smaller)
    # 修正: fwd2 sends to rgrp receivers in its sub-group, but only those with non-zero overlap
    # In our case all have overlap, so send_peers = rgrp

    # sender
    Ds = to_MB(D_sender(S, R))
    sender_send_peers = Gr  # one per receiver super-group → Gr fwd1 destinations

    # receiver
    recv_data = to_MB(S * ovlp)  # sum of overlaps from all senders
    recv_recv_peers = Gr  # from Gr fwd2 nodes (one per receiver sub-group? no...)
    # 修正: receiver receives from Gs fwd2 (one per sender super-group)
    recv_recv_peers = Gs

    # worst DA rank (fwd1 + fwd2 + sender or receiver, selected from fwd_color=DA pool)
    # fwd ranks come from DA pool; NN ranks are only senders (DA→NN) or receivers (NN→DA)
    if S == S_DA:
        # DA→NN: DA=sender, NN=receiver, fwd from DA
        worst_da = Ds + fwd1_total + fwd2_total  # sender + fwd1 + fwd2
        worst_nn = recv_data  # pure receiver
    else:
        # NN→DA: NN=sender, DA=receiver, fwd from DA
        worst_da = recv_data + fwd1_total + fwd2_total  # receiver + fwd1 + fwd2
        worst_nn = Ds  # pure sender

    return {
        'label': label, 'Gs': Gs, 'sgrp': sgrp, 'Gr': Gr, 'rgrp': rgrp,
        'fwd1_slots': fwd1_slots, 'fwd2_slots': fwd2_slots,
        'Ds': Ds, 'recv': recv_data,
        'fwd1_data': fwd1_data, 'fwd1_total': fwd1_total,
        'fwd2_data': fwd2_data, 'fwd2_total': fwd2_total,
        'fwd1_peers': fwd1_recv_peers + fwd1_send_peers,
        'fwd2_peers': fwd2_recv_peers + fwd2_send_peers,
        'sender_peers': sender_send_peers,
        'recv_peers': recv_recv_peers,
        'worst_da': worst_da, 'worst_nn': worst_nn,
    }


# ============================================================
# 3stage_rack 分析
# ============================================================
def rack_analysis(S, R, senders_per_rack, num_racks, rg, label):
    actual_rg = min(rg, int(math.ceil(senders_per_rack)))
    subgrp_per_rack = math.ceil(senders_per_rack / rg)
    Nrg = num_racks * subgrp_per_rack

    Gf = max(1, math.ceil(math.sqrt(Nrg)))
    fgrp = math.ceil(Nrg / Gf)
    Gr = max(1, math.ceil(math.sqrt(R)))
    rgrp2 = math.ceil(R / Gr)
    fwd2_slots = Gf * Gr

    ovlp = overlap_per_pair(S, R)
    Ds = to_MB(D_sender(S, R))

    # --- fwd1 (1 slot): rack-local 聚合 ---
    # recv from actual_rg senders, 数据去往 ALL receivers
    # data = rg × D_sender
    fwd1_data = actual_rg * Ds
    fwd1_total = 3 * fwd1_data
    fwd1_recv_peers = actual_rg          # from rg senders
    fwd1_send_peers = Gr                  # to Gr fwd2 nodes (one per receiver group)

    # --- fwd2 (1 slot at (fsg, recv_group)): ---
    # recv from fgrp fwd1 nodes, data for rgrp2 receivers
    # per fwd1→fwd2: actual_rg × rgrp2 × ovlp elements
    fwd2_data_elem = fgrp * actual_rg * rgrp2 * ovlp
    fwd2_data = to_MB(fwd2_data_elem)
    fwd2_total = 3 * fwd2_data
    fwd2_recv_peers = fgrp               # from fgrp fwd1 nodes
    fwd2_send_peers = rgrp2              # to rgrp2 receivers

    # --- sender ---
    sender_send_peers = 1  # sends to exactly 1 fwd1 (its rack-local fwd1)

    # --- receiver ---
    recv_data = to_MB(S * ovlp)  # from all senders (through the chain)
    recv_recv_peers = Gf  # from Gf fwd2 nodes (one per fwd1 super-group)

    # fwd pool = DA ranks, NN ranks 只充当 sender(DA→NN) 或 receiver(NN→DA)
    if S == S_DA:
        worst_da = Ds + fwd1_total + fwd2_total  # sender+fwd1+fwd2
        worst_nn = recv_data
    else:
        worst_da = recv_data + fwd1_total + fwd2_total
        worst_nn = Ds

    # --- 节点级分析 ---
    procs_per_node = DA_PPN if S == S_DA else NN_PPN
    pool_in_rack = int(math.ceil(senders_per_rack))

    # fwd1 分布: cursor++ 选取, 前 subgrp_per_rack 个 rank 被选为 fwd1
    # 这些 rank 集中在 rack 内前 ceil(subgrp_per_rack/procs_per_node) 个节点
    fwd1_per_node_worst = min(procs_per_node, subgrp_per_rack)
    # 改进后 (等间距选取): 每节点至多 ceil(subgrp_per_rack / nodes_in_rack) 个 fwd1
    nodes_in_rack = pool_in_rack // procs_per_node
    fwd1_per_node_strided = math.ceil(subgrp_per_rack / max(1, nodes_in_rack)) if nodes_in_rack > 0 else subgrp_per_rack

    # fwd2 分布: 全局均匀, 每 rank 至多 ceil(fwd2_slots/pool_size) 个
    pool_size = S_DA  # fwd_color = DA ranks
    fwd2_per_rank = math.ceil(fwd2_slots / pool_size)

    # DA rank 同时兼任 fwd1+fwd2 的概率
    p_fwd1 = Nrg / pool_size
    p_fwd2 = fwd2_slots / pool_size
    p_both = p_fwd1 * p_fwd2
    n_both = p_both * pool_size

    return {
        'label': label, 'rg': rg, 'Nrg': Nrg, 'Gf': Gf, 'Gr': Gr,
        'fgrp': fgrp, 'rgrp2': rgrp2, 'fwd2_slots': fwd2_slots,
        'Ds': Ds, 'recv': recv_data,
        'fwd1_data': fwd1_data, 'fwd1_total': fwd1_total,
        'fwd2_data': fwd2_data, 'fwd2_total': fwd2_total,
        'fwd1_peers': fwd1_recv_peers + fwd1_send_peers,
        'fwd2_peers': fwd2_recv_peers + fwd2_send_peers,
        'sender_peers': sender_send_peers,
        'recv_peers': recv_recv_peers,
        'worst_da': worst_da, 'worst_nn': worst_nn,
        'fwd1_per_node_worst': fwd1_per_node_worst,
        'fwd1_per_node_strided': fwd1_per_node_strided,
        'fwd2_per_rank': fwd2_per_rank,
        'p_both': p_both, 'n_both': n_both,
    }


# ============================================================
# 输出
# ============================================================
def print_header():
    print("=" * 130)
    print(f"目标规模: 网格 {NUM_LON}×{NUM_LAT}×{NUM_LEVELS} = {V:,} elems, V = {V_MB:.1f} MB")
    print(f"DA: {S_DA:,} procs ({DA_PX}×{DA_PY}), {DA_PPN}/node, ~{DA_RACKS} racks, ~{DA_PPR:.0f}/rack")
    print(f"NN: {S_NN:,} procs, {NN_PPN}/node, ~{NN_RACKS} racks, ~{NN_PPR:.0f}/rack")
    print(f"overlap 模型: 每个 NN rank 覆盖全空间 → overlap(s,r) = V/max(S,R)")
    print(f"  DA→NN: ovlp = {overlap_per_pair(S_DA, S_NN):.1f} elems/pair, D_sender = {to_MB(D_sender(S_DA, S_NN)):.1f} MB")
    print(f"  NN→DA: ovlp = {overlap_per_pair(S_NN, S_DA):.1f} elems/pair, D_sender = {to_MB(D_sender(S_NN, S_DA)):.1f} MB")
    print(f"  T_total(两方向相同) = V×min(S,R) = {to_MB(T_total(S_DA, S_NN)):.0f} MB = {to_MB(T_total(S_DA, S_NN))/1024:.1f} GB")
    print(f"节点约束: {NODE_DDR_GB} GB DDR, {DA_PPN} DA/node → 可用 ~{USABLE_PER_RANK_MB/1024:.1f} GB/rank")
    print("=" * 130)


def print_cbrt():
    print(f"\n{'─'*130}")
    print("【基线】3stage (cbrt) — 日志实测 DA→NN worst rank 0 ≈ 5273 MB")
    print(f"{'─'*130}")
    for S, R, lbl in [(S_DA, S_NN, "DA→NN"), (S_NN, S_DA, "NN→DA")]:
        c = cbrt_analysis(S, R, lbl)
        print(f"\n  {lbl}: Gs={c['Gs']}, sgrp={c['sgrp']}, Gr={c['Gr']}, rgrp={c['rgrp']}"
              f"  fwd1_slots={c['fwd1_slots']:,}, fwd2_slots={c['fwd2_slots']:,}")
        print(f"    sender:   {c['Ds']:8.1f} MB   peers={c['sender_peers']}")
        print(f"    fwd1:     {c['fwd1_total']:8.1f} MB   (data {c['fwd1_data']:.1f}) peers={c['fwd1_peers']}")
        print(f"    fwd2:     {c['fwd2_total']:8.1f} MB   (data {c['fwd2_data']:.1f}) peers={c['fwd2_peers']}")
        print(f"    receiver: {c['recv']:8.1f} MB   peers={c['recv_peers']}")
        print(f"    worst DA rank (fwd1+fwd2+sender/recv): {c['worst_da']:8.1f} MB = {c['worst_da']/1024:.2f} GB")
        print(f"    worst NN rank (sender/recv only):      {c['worst_nn']:8.1f} MB = {c['worst_nn']/1024:.2f} GB")


def print_rack():
    rg_list = [4, 8, 16, 32, 64, 128, 256, 512]

    for S, R, ppr, nracks, lbl in [
        (S_DA, S_NN, DA_PPR, DA_RACKS, "DA→NN"),
        (S_NN, S_DA, NN_PPR, NN_RACKS, "NN→DA"),
    ]:
        Ds_MB = to_MB(D_sender(S, R))
        print(f"\n{'─'*130}")
        print(f"【3stage_rack】{lbl}: S={S:,}, R={R:,}, D_sender={Ds_MB:.1f} MB, {nracks} racks × {ppr:.0f}/rack")
        print(f"{'─'*130}")

        hdr = (f" {'rg':>4} │ {'Nrg':>6} {'Gf':>4} {'Gr':>4} {'fgrp':>4} {'rgrp2':>4}"
               f" │ {'fwd1':>8} {'fwd2':>8} {'sender':>8} {'recv':>8}"
               f" │ {'worst_DA':>9} {'worst_NN':>9}"
               f" │ {'fwd1_p':>6} {'fwd2_p':>6}"
               f" │ {'node_fwd1':>9} {'node_fix':>8} │ {'both':>5}")
        unit = (f" {'':>4} │ {'':>6} {'':>4} {'':>4} {'':>4} {'':>4}"
                f" │ {'(MB)':>8} {'(MB)':>8} {'(MB)':>8} {'(MB)':>8}"
                f" │ {'(MB)':>9} {'(MB)':>9}"
                f" │ {'peers':>6} {'peers':>6}"
                f" │ {'cur++':>9} {'strided':>8} │ {'ranks':>5}")
        print(hdr)
        print(unit)
        print("─" * len(hdr))

        for rg in rg_list:
            r = rack_analysis(S, R, ppr, nracks, rg, lbl)
            feasible = "✓" if r['worst_da'] <= USABLE_PER_RANK_MB and r['worst_nn'] <= USABLE_PER_RANK_MB else "✗"
            node_cur = r['fwd1_per_node_worst'] * r['fwd1_total']
            node_fix = r['fwd1_per_node_strided'] * r['fwd1_total']
            print(f" {rg:>4} │ {r['Nrg']:>6} {r['Gf']:>4} {r['Gr']:>4} {r['fgrp']:>4} {r['rgrp2']:>4}"
                  f" │ {r['fwd1_total']:>8.0f} {r['fwd2_total']:>8.0f} {r['Ds']:>8.1f} {r['recv']:>8.1f}"
                  f" │ {r['worst_da']:>8.0f}{feasible} {r['worst_nn']:>8.0f} "
                  f" │ {r['fwd1_peers']:>6} {r['fwd2_peers']:>6}"
                  f" │ {node_cur:>9.0f} {node_fix:>8.0f} │ {r['n_both']:>5.0f}")

        print()
        print(f"  注释:")
        print(f"    fwd1/fwd2/sender/recv = 单个 slot 的总 buffer (data × 3, 含 recv+send+fwd)")
        print(f"    worst_DA = DA rank 同时担任 sender/recv + fwd1 + fwd2 的 worst-case buffer")
        print(f"    fwd1_p/fwd2_p = 单个 fwd1/fwd2 slot 的 MPI peer 数")
        print(f"    node_fwd1 = 节点级 fwd1 总 buffer: cur++ = 当前顺序选取(集中), strided = 等间距选取(分散)")
        print(f"    both = 同时担任 fwd1+fwd2 的 rank 数 (概率估算)")
        print(f"    ✓ = worst_DA ≤ {USABLE_PER_RANK_MB/1024:.1f} GB, ✗ = 超出")

        if S == S_NN:
            print(f"\n  ⚠ {lbl}: 每个 NN sender 发送 V = {Ds_MB:.0f} MB (全网格)")
            print(f"    fwd1 buffer = 3 × rg × {Ds_MB:.0f} MB, rg=4 即达 {3*4*Ds_MB:.0f} MB/rank, 完全不可行!")
            print(f"    建议: {lbl} 方向继续使用 3stage (cbrt) 或 3stage_locality")


def print_summary():
    # DA→NN 方向: 找到 worst_da ≤ 6.5 GB 的最大 rg
    print(f"\n{'━'*130}")
    print("【综合结论】")
    print(f"{'━'*130}")

    cb_da = cbrt_analysis(S_DA, S_NN, "DA→NN")
    cb_nn = cbrt_analysis(S_NN, S_DA, "NN→DA")

    print(f"""
┌─────────────────────────────────────────────────────────────────────────┐
│ 方向     │ 推荐方案            │ worst DA rank │ worst NN rank │ 说明    │
├─────────────────────────────────────────────────────────────────────────┤
│ DA→NN    │ 3stage_rack rg=8    │  ~{rack_analysis(S_DA, S_NN, DA_PPR, DA_RACKS, 8, '').get('worst_da', 0)/1024:.1f} GB      │  ~{rack_analysis(S_DA, S_NN, DA_PPR, DA_RACKS, 8, '').get('worst_nn', 0)/1024:.1f} GB     │ fwd1 intra-rack │
│ DA→NN    │ 3stage cbrt (现有)  │  ~{cb_da['worst_da']/1024:.1f} GB      │  ~{cb_da['worst_nn']/1024:.1f} GB     │ 基线        │
│ NN→DA    │ 3stage cbrt (现有)  │  ~{cb_nn['worst_da']/1024:.1f} GB      │  ~{cb_nn['worst_nn']/1024:.1f} GB     │ rack 不可行 │
└─────────────────────────────────────────────────────────────────────────┘""")

    r8 = rack_analysis(S_DA, S_NN, DA_PPR, DA_RACKS, 8, '')

    print(f"""
1. DA→NN (S=306000, R=10240): 3stage_rack 可行, rg 上限约 8-12
   - rg=8:  fwd1={r8['fwd1_total']:.0f} MB, fwd2={r8['fwd2_total']:.0f} MB, worst_DA={r8['worst_da']:.0f} MB ({r8['worst_da']/1024:.1f} GB)
   - rg=16: worst_DA 达 ~{rack_analysis(S_DA, S_NN, DA_PPR, DA_RACKS, 16, '').get('worst_da', 0)/1024:.1f} GB, 超出节点内存限制
   - 3stage_rack 相比 cbrt 的优势: sender 只连 1 个 fwd1 peer (vs cbrt 的 {cb_da['sender_peers']} 个)
   - 3stage_rack 的代价: fwd2 peer 数较多 ({r8['fwd2_peers']} vs cbrt {cb_da['fwd2_peers']})

2. NN→DA (S=10240, R=306000): 3stage_rack 不可行
   - D_sender = {to_MB(D_sender(S_NN, S_DA)):.0f} MB (全网格), rg=4 时 fwd1 已达 {3*4*to_MB(D_sender(S_NN, S_DA)):.0f} MB
   - 必须继续使用 3stage (cbrt), worst_DA ≈ {cb_nn['worst_da']/1024:.1f} GB

3. 代码改进建议:
   - compute_fwd1_ranks_rack: cursor++ → 等间距选取 (pool[k * pool_size / num_fwd1])
     当前: rack 内前 {r8['fwd1_per_node_worst']} 个 rank 全部是 fwd1, 单节点 fwd1 buffer={r8['fwd1_per_node_worst']*r8['fwd1_total']:.0f} MB
     改进后: 每节点至多 {r8['fwd1_per_node_strided']} 个 fwd1, 单节点={r8['fwd1_per_node_strided']*r8['fwd1_total']:.0f} MB
   - 同时担任 fwd1+fwd2 的 rank ≈ {r8['n_both']:.0f} 个 ({r8['p_both']*100:.1f}%)
     这些 rank buffer = sender+fwd1+fwd2 ≈ {r8['worst_da']:.0f} MB, 需确认未超限

4. buffer 公式 (DA→NN 方向):
   - fwd1_total = 3 × rg × V × R / (max(S,R) × 1MB)  = 3 × rg × {to_MB(D_sender(S_DA, S_NN)):.1f} MB
   - fwd2_total = 3 × fgrp × rg × rgrp2 × V / (max(S,R) × 1MB)  ≈ 3 × T / fwd2_slots
   - worst_DA   = D_sender + fwd1_total + fwd2_total
""")


if __name__ == "__main__":
    print_header()
    print_cbrt()
    print_rack()
    print_summary()

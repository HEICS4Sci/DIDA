#!/usr/bin/env python3
"""
对比三种方案在 DA→NN (S=306000, R=10240) 目标规模下的 buffer。

1. 3stage (cbrt):        现有基线
2. 3stage_rack:          当前实现 (fwd1 不拆分 receiver)
3. rack_cbrt (proposed): fwd1 = (rack 子组, receiver 超级组), 两维索引

rack_cbrt 本质: 用 rack 子组 替代 cbrt 的 sender 子组, 保留 receiver 维度拆分。
"""
import math

V = 3600 * 1801 * 70  # 453,852,000 elements
ELEM = 8
V_MB = V * ELEM / (1024**2)

S_DA, S_NN = 306_000, 10_240
DA_RACKS = 150
DA_PPR = S_DA / DA_RACKS  # ~2040

USABLE_GB = 6.3

def to_MB(elems): return elems * ELEM / (1024**2)

ovlp = V / max(S_DA, S_NN)  # 1483.2 elements per pair
D_s = to_MB(ovlp * S_NN)     # 115.9 MB per DA sender


def cbrt_baseline():
    Gs1 = math.ceil(S_DA ** (1/3))  # 68
    Gs2 = Gs1                        # 68
    sgrp = math.ceil(S_DA / (Gs1 * Gs2))  # 67
    Gr1 = math.ceil(S_NN ** (1/3))  # 22
    Gr2 = Gr1                        # 22
    rgrp = math.ceil(S_NN / (Gr1 * Gr2))  # 22
    recv_per_super = Gr2 * rgrp  # 484

    fwd1_data = to_MB(sgrp * recv_per_super * ovlp)
    fwd1_total = 3 * fwd1_data
    fwd2_data = to_MB(Gs2 * sgrp * rgrp * ovlp)
    fwd2_total = 3 * fwd2_data
    sender_peers = Gr1  # cross-rack possible
    worst = D_s + fwd1_total + fwd2_total
    return {'name': 'cbrt (baseline)', 'rg': f'sgrp={sgrp}',
            'fwd1_total': fwd1_total, 'fwd2_total': fwd2_total,
            'sender_peers': sender_peers, 'sender_intra_rack': 'no',
            'worst': worst, 'Gr1': Gr1, 'Gs2': Gs2, 'sgrp': sgrp, 'rgrp': rgrp}


def rack_current(rg):
    Nrg = DA_RACKS * math.ceil(DA_PPR / rg)
    Gf = max(1, math.ceil(math.sqrt(Nrg)))
    fgrp = math.ceil(Nrg / Gf)
    Gr = max(1, math.ceil(math.sqrt(S_NN)))
    rgrp2 = math.ceil(S_NN / Gr)

    fwd1_data = to_MB(min(rg, int(math.ceil(DA_PPR))) * ovlp * S_NN)
    fwd1_total = 3 * fwd1_data
    fwd2_data = to_MB(fgrp * rg * rgrp2 * ovlp)
    fwd2_total = 3 * fwd2_data
    worst = D_s + fwd1_total + fwd2_total
    return {'name': 'rack (current)', 'rg': rg,
            'fwd1_total': fwd1_total, 'fwd2_total': fwd2_total,
            'sender_peers': 1, 'sender_intra_rack': 'yes(1)',
            'worst': worst}


def rack_cbrt(rg):
    """改进方案: fwd1 = (rack 子组, recv 超级组), 两维索引"""
    Nrg = DA_RACKS * math.ceil(DA_PPR / rg)
    actual_rg = min(rg, int(math.ceil(DA_PPR)))

    # receiver 维度复用 cbrt 分解
    Gr1 = math.ceil(S_NN ** (1/3))  # 22
    Gr2 = Gr1                        # 22
    rgrp = math.ceil(S_NN / (Gr1 * Gr2))  # 22
    recv_per_super = Gr2 * rgrp  # 484

    # sender 维度: rack 子组做 sqrt 分解
    Gs1_rack = max(1, math.ceil(math.sqrt(Nrg)))
    Gs2_rack = math.ceil(Nrg / Gs1_rack)

    # --- fwd1: (rack 子组, recv 超级组) ---
    fwd1_slots = Nrg * Gr1
    fwd1_data = to_MB(actual_rg * recv_per_super * ovlp)
    fwd1_total = 3 * fwd1_data
    fwd1_recv_peers = actual_rg  # from rg senders
    fwd1_send_peers = Gr2        # to Gr2 fwd2 (one per recv sub-group within super-group)

    # --- fwd2: (sender 超级组, recv 子组) --- 与 cbrt 结构相同
    fwd2_slots = Gs1_rack * (Gr1 * Gr2)
    fwd2_data = to_MB(Gs2_rack * actual_rg * rgrp * ovlp)
    fwd2_total = 3 * fwd2_data
    fwd2_recv_peers = Gs2_rack   # from Gs2_rack fwd1 (same super-group)
    fwd2_send_peers = rgrp       # to rgrp receivers

    sender_peers = Gr1  # to Gr1 fwd1 (one per recv super-group), ALL intra-rack!

    worst = D_s + fwd1_total + fwd2_total
    senders_per_super = Gs2_rack * actual_rg

    return {'name': 'rack_cbrt (proposed)', 'rg': rg,
            'Nrg': Nrg, 'Gs1': Gs1_rack, 'Gs2': Gs2_rack,
            'Gr1': Gr1, 'Gr2': Gr2, 'rgrp': rgrp,
            'fwd1_slots': fwd1_slots, 'fwd2_slots': fwd2_slots,
            'fwd1_data': fwd1_data, 'fwd1_total': fwd1_total,
            'fwd2_data': fwd2_data, 'fwd2_total': fwd2_total,
            'sender_peers': sender_peers, 'sender_intra_rack': f'yes({sender_peers})',
            'fwd1_peers': fwd1_recv_peers + fwd1_send_peers,
            'fwd2_peers': fwd2_recv_peers + fwd2_send_peers,
            'worst': worst, 'senders_per_super': senders_per_super}


def main():
    cb = cbrt_baseline()
    print("=" * 120)
    print("DA→NN (S=306,000, R=10,240) 三方案对比")
    print(f"V={V_MB:.1f} MB, ovlp={ovlp:.1f} elem/pair, D_sender={D_s:.1f} MB, 可用 ≤{USABLE_GB} GB/rank")
    print("=" * 120)

    print(f"\n{'─'*120}")
    print(f"{'方案':<22} {'rg':>4} │ {'fwd1_total':>10} {'fwd2_total':>10} {'worst_DA':>10} │ {'sender':>8} {'rack内?':>8} │ 状态")
    print(f"{'─'*120}")

    # cbrt baseline
    print(f"{'cbrt (baseline)':<22} {'67':>4} │ {cb['fwd1_total']:>9.0f}M {cb['fwd2_total']:>9.0f}M {cb['worst']:>9.0f}M │ "
          f"{cb['sender_peers']:>6}个 {'否':>6} │ {'✓' if cb['worst']/1024 <= USABLE_GB else '✗'} ({cb['worst']/1024:.1f} GB)")

    # current rack for different rg
    for rg in [4, 8, 16, 32]:
        r = rack_current(rg)
        print(f"{'rack (current)':<22} {rg:>4} │ {r['fwd1_total']:>9.0f}M {r['fwd2_total']:>9.0f}M {r['worst']:>9.0f}M │ "
              f"{r['sender_peers']:>6}个 {'是(1)':>6} │ {'✓' if r['worst']/1024 <= USABLE_GB else '✗'} ({r['worst']/1024:.1f} GB)")

    print(f"{'─'*120}")

    # proposed rack_cbrt
    for rg in [16, 32, 64, 96, 128, 256, 512]:
        r = rack_cbrt(rg)
        print(f"{'rack_cbrt (proposed)':<22} {rg:>4} │ {r['fwd1_total']:>9.0f}M {r['fwd2_total']:>9.0f}M {r['worst']:>9.0f}M │ "
              f"{r['sender_peers']:>6}个 {'是(22)':>6} │ {'✓' if r['worst']/1024 <= USABLE_GB else '✗'} ({r['worst']/1024:.1f} GB)")

    print(f"{'─'*120}")
    print()

    # 详细输出 rack_cbrt rg=32 (sweet spot)
    r = rack_cbrt(32)
    print(f"【rack_cbrt rg=32 详细】")
    print(f"  Nrg={r['Nrg']}, Gs1_rack={r['Gs1']}, Gs2_rack={r['Gs2']}")
    print(f"  Gr1={r['Gr1']}, Gr2={r['Gr2']}, rgrp={r['rgrp']}")
    print(f"  senders_per_super_group = Gs2_rack × rg = {r['Gs2']} × 32 = {r['senders_per_super']}")
    print(f"  fwd1: slots={r['fwd1_slots']:,}, data={r['fwd1_data']:.1f} MB, total={r['fwd1_total']:.0f} MB, peers={r['fwd1_peers']}")
    print(f"  fwd2: slots={r['fwd2_slots']:,}, data={r['fwd2_data']:.1f} MB, total={r['fwd2_total']:.0f} MB, peers={r['fwd2_peers']}")
    print(f"  worst_DA = {D_s:.1f} + {r['fwd1_total']:.0f} + {r['fwd2_total']:.0f} = {r['worst']:.0f} MB ({r['worst']/1024:.2f} GB)")
    print()

    # 对比分析
    print("【对比分析】")
    print(f"                       cbrt         rack(rg=4)    rack_cbrt(rg=32)  rack_cbrt(rg=96)")
    r4 = rack_current(4)
    r32 = rack_cbrt(32)
    r96 = rack_cbrt(96)
    print(f"  fwd1 total:      {cb['fwd1_total']:>8.0f} MB   {r4['fwd1_total']:>8.0f} MB    {r32['fwd1_total']:>8.0f} MB       {r96['fwd1_total']:>8.0f} MB")
    print(f"  fwd2 total:      {cb['fwd2_total']:>8.0f} MB   {r4['fwd2_total']:>8.0f} MB    {r32['fwd2_total']:>8.0f} MB       {r96['fwd2_total']:>8.0f} MB")
    print(f"  worst DA rank:   {cb['worst']:>8.0f} MB   {r4['worst']:>8.0f} MB    {r32['worst']:>8.0f} MB       {r96['worst']:>8.0f} MB")
    print(f"                   ({cb['worst']/1024:.1f} GB)    ({r4['worst']/1024:.1f} GB)     ({r32['worst']/1024:.1f} GB)        ({r96['worst']/1024:.1f} GB)")
    print(f"  sender peers:    {cb['sender_peers']:>8} 个    {1:>8} 个     {r32['sender_peers']:>8} 个        {r96['sender_peers']:>8} 个")
    print(f"  stage 0 rack内?  {'否':>8}      {'是':>8}       {'是':>8}          {'是':>8}")
    print()

    # 核心公式对比
    print("【核心公式】")
    print(f"  fwd1 数据量:")
    print(f"    cbrt:       sgrp × (Gr2×rgrp) × ovlp = {cb['sgrp']} × {cb['Gr1']*cb['rgrp']} × {ovlp:.0f} = {to_MB(cb['sgrp']*cb['Gr1']*cb['rgrp']*cb['rgrp']*ovlp):.0f}...")
    print(f"    cbrt:       sgrp × recv_per_super × ovlp = 67 × 484 × {ovlp:.0f}")
    print(f"    rack:       rg   × R              × ovlp = rg × {S_NN} × {ovlp:.0f}  (全部 receiver!)")
    print(f"    rack_cbrt:  rg   × recv_per_super × ovlp = rg × 484 × {ovlp:.0f}  (1/Gr1 receiver)")
    print(f"")
    print(f"    rack / cbrt        = rg × R / (sgrp × recv_per_super)")
    print(f"    rack_cbrt / cbrt   = rg / sgrp")
    print(f"      rg=32: 32/67 = {32/67:.2f}× (比 cbrt 更小!)")
    print(f"      rg=64: 64/67 = {64/67:.2f}× (接近 cbrt)")
    print(f"      rg=96: 96/67 = {96/67:.2f}× (略大于 cbrt)")


if __name__ == "__main__":
    main()

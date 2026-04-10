#!/usr/bin/env python3
import math, os

template_path = os.path.join(os.path.dirname(__file__), "zyx_m16-l512.input")
with open(template_path) as f:
    template = f.read()

configs = [
    (192, 4096),  # base
    (288, None), (480, None), (816, None), (1392, None),
    (2160, None), (3600, None), (5280, None), (7680, None), (10224, None),
]

base_m, base_l = 192, 4096
for i, (m, l_override) in enumerate(configs):
    if l_override is not None:
        l = l_override
    else:
        raw = base_l * (m / base_m) ** 3
        l = int(round(raw / 16)) * 16

    # perlin_member_counts: length 153, sum = m
    base_cnt = m // 153
    remainder = m % 153
    if remainder > 0:
        perlin = f"{remainder}*{base_cnt+1}, {153-remainder}*{base_cnt}"
    else:
        perlin = f"153*{base_cnt}"

    content = template
    content = content.replace("atm_ensemble_total = 16", f"atm_ensemble_total = {m}")
    content = content.replace("svr_ensemble = 16", f"svr_ensemble = {m}")
    content = content.replace("member_total = 16", f"member_total = {m}")
    content = content.replace("atm_stride = 512", f"atm_stride = {l}")
    content = content.replace("da_group = 512", f"da_group = {l}")
    content = content.replace("da_stride = 512", f"da_stride = {l}")
    content = content.replace("perlin_member_counts = 16*1, 137*0", f"perlin_member_counts = {perlin}")
    content = content.replace("da_output_on = 1", "da_output_enabled = .true.\n    da_run_enabled = .true.")

    fname = f"zyx_m{m}-l{l}.input"
    out_path = os.path.join(os.path.dirname(__file__), fname)
    with open(out_path, "w") as f:
        f.write(content)
    print(f"{fname}: m={m}, l={l}, perlin=[{perlin}], sum_check={remainder*(base_cnt+1)+(153-remainder)*base_cnt}")

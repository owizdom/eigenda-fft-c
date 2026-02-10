#!/usr/bin/env python3
import csv
import matplotlib.pyplot as plt
import numpy as np

sizes = []
scales = []
go_times = []
c_times = []
speedups = []

with open('comparison.csv', 'r') as f:
    reader = csv.DictReader(f)
    for row in reader:
        sizes.append(int(row['Size']))
        scales.append(int(row['Scale']))
        go_times.append(int(row['Go_ns']) / 1_000_000)
        c_times.append(int(row['C_ns']) / 1_000_000)
        speedups.append(float(row['Speedup']))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

go_color = '#3498db'
c_color = '#e74c3c'
speedup_color = '#27ae60'

# Left: bar comparison
x = np.arange(len(sizes))
width = 0.35
labels = [f'2^{s}\n({sz:,})' for s, sz in zip(scales, sizes)]

bars_go = ax1.bar(x - width/2, go_times, width, label='Go (EigenDA)', color=go_color, alpha=0.85)
bars_c = ax1.bar(x + width/2, c_times, width, label='C (ours)', color=c_color, alpha=0.85)

ax1.set_xlabel('FFT Size', fontsize=12)
ax1.set_ylabel('Time (ms)', fontsize=12)
ax1.set_title('BN254 FFT: Go vs C', fontsize=14, fontweight='bold')
ax1.set_xticks(x)
ax1.set_xticklabels(labels)
ax1.set_yscale('log')
ax1.legend(fontsize=11)
ax1.grid(axis='y', alpha=0.3)

for bar, t in zip(bars_go, go_times):
    label = f'{t:.1f}ms' if t >= 1 else f'{t*1000:.0f}us'
    ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() * 1.15,
             label, ha='center', va='bottom', fontsize=8)
for bar, t in zip(bars_c, c_times):
    label = f'{t:.1f}ms' if t >= 1 else f'{t*1000:.0f}us'
    ax1.text(bar.get_x() + bar.get_width()/2, bar.get_height() * 1.15,
             label, ha='center', va='bottom', fontsize=8)

# Right: speedup
bars_s = ax2.bar(x, speedups, color=speedup_color, alpha=0.85, edgecolor='black', linewidth=0.5)
ax2.axhline(y=1, color='gray', linestyle='--', linewidth=1, alpha=0.5)
ax2.set_xlabel('FFT Size', fontsize=12)
ax2.set_ylabel('Speedup (x)', fontsize=12)
ax2.set_title('C Speedup over Go', fontsize=14, fontweight='bold')
ax2.set_xticks(x)
ax2.set_xticklabels(labels)
ax2.grid(axis='y', alpha=0.3)

for i, (xi, s) in enumerate(zip(x, speedups)):
    ax2.text(xi, s + 0.05, f'{s:.1f}x', ha='center', fontsize=11, fontweight='bold')

plt.tight_layout()
plt.savefig('benchmark_graph.png', dpi=150, bbox_inches='tight')
print('Saved benchmark_graph.png')

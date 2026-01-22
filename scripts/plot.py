import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches

# Read BLAST results
blast_file = "Sample_001.blast.txt"
df = pd.read_csv(blast_file, sep='\t')

# Create figure
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 10))

# Color palette
colors = plt.cm.Set3(range(len(df)))

# Reference length
ref_length = df['slen'].iloc[0]

# Plot 1: Query alignments
ax1.set_xlim(0, df['qlen'].max() + 50)
ax1.set_ylim(-0.5, len(df) - 0.5)
ax1.set_xlabel('Query Position (bp)', fontsize=12, fontweight='bold')
ax1.set_ylabel('Sample ID', fontsize=12, fontweight='bold')
ax1.set_title('Query Sequence Alignments', fontsize=14, fontweight='bold')

for idx, row in df.iterrows():
    qstart = row['qstart']
    qend = row['qend']
    qlen = row['qlen']
    
    # Full query sequence (light gray)
    rect_full = patches.Rectangle((0, idx - 0.3), qlen, 0.6, 
                                   linewidth=1, edgecolor='gray', 
                                   facecolor='lightgray', alpha=0.3)
    ax1.add_patch(rect_full)
    
    # Aligned region (colored)
    rect_align = patches.Rectangle((min(qstart, qend), idx - 0.3), 
                                    abs(qend - qstart), 0.6,
                                    linewidth=2, edgecolor='black', 
                                    facecolor=colors[idx], alpha=0.8)
    ax1.add_patch(rect_align)
    
    # Add labels
    ax1.text(-30, idx, row['qseqid'], va='center', ha='right', fontsize=9)
    ax1.text(qlen + 10, idx, f"{qstart}-{qend}", va='center', fontsize=8)

ax1.set_yticks(range(len(df)))
ax1.set_yticklabels([])
ax1.grid(True, alpha=0.3, axis='x')
ax1.axhline(y=-0.5, color='black', linewidth=1.5)

# Plot 2: Subject (reference) alignments
ax2.set_xlim(0, ref_length + 50)
ax2.set_ylim(-0.5, len(df) - 0.5)
ax2.set_xlabel('Subject (Reference) Position (bp)', fontsize=12, fontweight='bold')
ax2.set_ylabel('Sample ID', fontsize=12, fontweight='bold')
ax2.set_title(f'Alignment to Reference: {df["sseqid"].iloc[0]} (Length: {ref_length} bp)', 
              fontsize=14, fontweight='bold')

# Draw reference sequence
for idx in range(len(df)):
    rect_ref = patches.Rectangle((0, idx - 0.3), ref_length, 0.6,
                                  linewidth=1, edgecolor='gray',
                                  facecolor='lightgray', alpha=0.3)
    ax2.add_patch(rect_ref)

for idx, row in df.iterrows():
    sstart = row['sstart']
    send = row['send']
    
    # Handle reverse strand (when sstart > send)
    start_pos = min(sstart, send)
    end_pos = max(sstart, send)
    
    # Aligned region on reference
    rect_align = patches.Rectangle((start_pos, idx - 0.3), 
                                    end_pos - start_pos, 0.6,
                                    linewidth=2, edgecolor='black',
                                    facecolor=colors[idx], alpha=0.8)
    ax2.add_patch(rect_align)
    
    # Add strand direction arrow
    if sstart > send:  # Reverse strand
        arrow = patches.FancyArrow(end_pos, idx, -50, 0, 
                                   width=0.15, head_width=0.3, 
                                   head_length=20, fc='red', ec='red')
    else:  # Forward strand
        arrow = patches.FancyArrow(start_pos, idx, 50, 0,
                                   width=0.15, head_width=0.3,
                                   head_length=20, fc='green', ec='green')
    ax2.add_patch(arrow)
    
    # Labels
    ax2.text(-30, idx, row['qseqid'], va='center', ha='right', fontsize=9)
    ax2.text(ref_length + 10, idx, f"{sstart}-{send}", va='center', fontsize=8)

ax2.set_yticks(range(len(df)))
ax2.set_yticklabels([])
ax2.grid(True, alpha=0.3, axis='x')
ax2.axhline(y=-0.5, color='black', linewidth=1.5)

plt.tight_layout()
plt.savefig('blast_alignment_plot.png', dpi=300, bbox_inches='tight')
plt.savefig('blast_alignment_plot.pdf', bbox_inches='tight')
print("Plot saved as 'blast_alignment_plot.png' and 'blast_alignment_plot.pdf'")
plt.show()

# Print alignment summary
print("\n" + "="*70)
print("ALIGNMENT SUMMARY")
print("="*70)
for idx, row in df.iterrows():
    strand = "(-)" if row['sstart'] > row['send'] else "(+)"
    coverage_query = (row['length'] / row['qlen']) * 100
    coverage_subject = (row['length'] / row['slen']) * 100
    print(f"{row['qseqid']:12s} | Query: {row['qstart']:4d}-{row['qend']:4d} ({coverage_query:5.1f}%) | "
          f"Subject: {row['sstart']:4d}-{row['send']:4d} ({coverage_subject:5.1f}%) | "
          f"Strand: {strand} | Identity: {row['pident']:.1f}%")
print("="*70)

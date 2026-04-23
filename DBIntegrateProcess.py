'''
 
 Draw a pie chart

'''

import matplotlib.pyplot as plt
import numpy as np
import matplotlib.colors as mcolors
import random


# plt.rcParams["font.sans-serif"] = "Arial"  # Set the font to Arial
plt.rcParams['pdf.fonttype'] = 42  # Set the PDF font type so Adobe Illustrator keeps the text as editable fonts
plt.rcParams['ps.fonttype'] = 42


def plot_pie (data, 
              labels, 
              save_path, 
              colors=None, 
              figsize=(12, 9),
              fontsize=18,
              title="Gradient Pie Chart"):
    """
    Draw a pie chart with gradient-style styling
    """
    _, ax = plt.subplots(figsize=figsize, subplot_kw=dict(aspect="equal"))

    base_colors = [
        '#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd',
        '#8c564b', '#e377c2', '#7f7f7f', '#bcbd22', '#17becf',
        '#aec7e8', '#ffbb78', '#98df8a', '#ff9896', '#c5b0d5',
        '#c49c94', '#f7b6d2', '#c7c7c7', '#dbdb8d', '#9edae5']
    if colors is None:  # Build the color list
        colors = base_colors[:len(data)]
    else:
        colors = [mcolors.to_rgb(color) if isinstance(color, str) else color for color in colors]
    
   
    # Compute the total count for percentage labels
    total = sum(data)
    # Draw the pie chart
    wedges, texts = ax.pie(data, labels=labels, colors=colors, 
                          startangle=90, wedgeprops=dict(width=0.3))
    
    # Apply the visual styling to each wedge
    for i, wedge in enumerate(wedges):
        wedge.set_facecolor(colors[i])
        wedge.set_edgecolor('white')
        wedge.set_linewidth(2.5)
    
    # Add percentage labels
    for i, wedge in enumerate(wedges):
        # Compute the angle
        angle = (wedge.theta2 + wedge.theta1) / 2
        # Compute the radial position
        r = wedge.r * 0.75  # Display inside the wedge
        # Compute the coordinates
        x = r * np.cos(np.radians(angle))
        y = r * np.sin(np.radians(angle))
        # Compute the percentage
        percentage = (data[i] / total) * 100
        ax.text(x, y, f'{data[i]}, {percentage:.1f}%', 
                ha='center', va='center', 
                fontsize=fontsize,
                color='black')
    
    # Style the label text
    for text in texts:
        text.set_fontsize(fontsize=fontsize)
        text.set_fontweight('bold')
        text.set_color('black')
    
    plt.title(title, fontsize=fontsize * 1.5, fontweight='bold', pad=20)
    plt.tight_layout()
    plt.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.close()



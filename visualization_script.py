import pandas as pd
import matplotlib.pyplot as plt
import textwrap
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter
from pathlib import Path

# создание обозначений работы с файлами и директориями 
project_dir = Path(__file__).resolve().parent
input_file = project_dir / "Methanogenesis_genes.xlsx"
output_dir = project_dir 

# чтение исходной таблицы генов
df = pd.read_excel(input_file)
df = df.sort_values("strand").sort_values("start").reset_index(drop=True)

# классификация генов по функциям
def class_gene(row):
    
    symbol = str(row["symbol"]).lower() if pd.notna(row["symbol"]) else ""
    name = str(row["name"]).lower()

    if "fpo" in symbol or "Fpo" in name:
        return "F420H2 dehydrogenase"

    elif "cdh" in symbol or symbol == "acsc":
        return "CODH/ACS complex"

    elif symbol == "acs":
        return "Acetate-CoA ligase"

    elif "coenzyme m" in name:
        return "MCR proteins"
    
    elif "mtr" in symbol:
        return "MTR protein"

df["group"] = df.apply(class_gene, axis=1)


# выбираем цвета для генов разных функций
colors = {
    "Acetate-CoA ligase": "#E9C46A",
    "CODH/ACS complex": "#9ACD32",
    "MTR protein": "#9400D3",
    "MCR proteins": "#E76F51",
    "F420H2 dehydrogenase": "#457B9D"
}

# создаем изображение хромосомы
fig, ax = plt.subplots(figsize=(19, 7))
genome_length = 3008626
ax.plot(
    [0, genome_length],
    [0, 0],
    color="black",
    linewidth=1,
    zorder=1
)

# располагаем сверху хромосомы гены 
df["midpoint"] = (df["start"] + df["end"]) / 2
for _, row in df.iterrows():

    start = row["start"]
    end = row["end"]
    strand = str(row["strand"])
    color = colors[row["group"]]

    if strand == "+":
        marker = ">"

    elif strand == "-":
        marker = "<"

    ax.scatter(
        [row["midpoint"]],
        [0],
        color=color,
        marker=marker,
        s=int(row["feature_interval_length"]/20),
        zorder=3
    )

df = df.sort_values("midpoint").reset_index(drop=True)

# настройка подписей 
lane_right_edges = []

label_gap = 150430

for _, row in df.iterrows():
    midpoint = row["midpoint"]
    if pd.notna(row["symbol"]):
        label = str(row["symbol"])
    else:
        label = str(row["name"])

    label = textwrap.fill(label, width=18)
    
    left_edge = midpoint - len(label) / 2
    right_edge = midpoint + len(label) / 2

    lane = 0
    while lane < len(lane_right_edges) and left_edge < lane_right_edges[lane] + label_gap:
        lane += 1

    if lane == len(lane_right_edges):
        lane_right_edges.append(0)

    lane_right_edges[lane] = right_edge

    if lane % 2 == 0:
        y_label = 0.4 + lane * 0.3
        vertical_alignment = "bottom"
    else:
        y_label = -(0.4 + lane * 0.3)
        vertical_alignment = "top"

    ax.plot( 
        [midpoint, midpoint], [0, y_label],
        color="gray", linewidth=0.7)

    ax.text(
        midpoint, y_label, label,
        ha="center", va=vertical_alignment, fontsize=8, color="black"
    )

# настройка осей
ax.set_xlim(0, genome_length)

def format_genes_pos(x, pos):
    pos_mb = x / 1000000
    return f"{pos_mb:.2f}"

ax.xaxis.set_major_formatter(
    plt.FuncFormatter(format_genes_pos)
)

ax.set_xlabel("Позиция в хромосоме, Mb", fontsize=12)

ax.set_ylim(
    -max(1, len(lane_right_edges) * 0.5),
    max(1, len(lane_right_edges) * 0.5)
)

ax.set_yticks([]) # убирает шкалу на вертикальной оси

# создаем легенду карты
legend_elements = [
    Patch(facecolor=color, label=group)
    for group, color in colors.items()
    if group in df["group"].values
]

ax.legend(
    handles=legend_elements,
    loc="upper right",
    fontsize=12
)

# сохранение изображения

plt.savefig(
    output_dir / "methanogenesis_genome_map.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()
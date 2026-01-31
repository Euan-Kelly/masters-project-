import argparse
import pandas as pd
import seaborn as sns
from matplotlib import pyplot as plt
import logging

print("start")

parser = argparse.ArgumentParser(description="creates histograph from samtools idxststats files",formatter_class=argparse.ArgumentDefaultsHelpFormatter)
parser.add_argument("-I1", required=True, help="scaleHD default Iidxstas file to be read")
parser.add_argument("-I2", required=True, help="scaleHD reincorporated Iidxstas file to be read")
parser.add_argument("-o", required=True, help="output filename")
parser.add_argument("-d", required=True, help="output directory")
#parser.add_argument("-t", required=True, help="type of information")

args = parser.parse_args()

default_IDX_file = args.I1
reincorp_IDX_file = args.I2
output = args.o
outdir = args.d

logging.basicConfig(filename = f"{outdir}/stats", level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')

def parse_idx_file(filename, label):
    read_count_CAG = {}
    with open(filename) as IDX:
        for line in IDX:
            segments = line.strip().split("\t")
            CAG_str = (segments[0].split("_")[0])
            if CAG_str != "*":
                CAG = int(CAG_str)
                count = int(segments[2])
                if CAG not in read_count_CAG:
                    read_count_CAG[CAG] = count
                else:
                    read_count_CAG[CAG] += count
    # Convert dict to list 
    return [[cag, count, label] for cag, count in read_count_CAG.items()]


logging.info("distribution start")

# Parse both files
data_default = parse_idx_file(default_IDX_file, "default")
data_reincorp = parse_idx_file(reincorp_IDX_file, "reincorporated")

# Combine
data = data_default + data_reincorp

#create dataframe
df = pd.DataFrame(data, columns=["CAG", "ReadCount","source"])

df_grouped = df.groupby("CAG").sum().reset_index()


# Get the top allele index and extract its position
# Get top 5 alleles by ReadCount
top_5_values = df.nlargest(9, "ReadCount")
#print(f"top5: {top_5_values}")

# Get the top allele CAG and extract its position
top_allele = top_5_values.iloc[0]["CAG"]

#print(top_5_values)
logging.info(f"top CAG lentgh {top_allele}")

range_distance = 9
second = None

# Iterate over the remaining top alleles
for i in range(1, 9):
    allele_position = top_5_values.iloc[i]["CAG"]
    if abs(allele_position - top_allele) > range_distance:
        second = allele_position
        break

if second == None:
    second=top_allele

#####################################################################
if outdir.split("/")[1] == "S23": 
    second = 53 #only for s517
#####################################################################


logging.info(f"Second allele: {second}")

df=df[df["CAG"].isin(range(second - 5, second + 60))]

# Plot histogram
plt.figure(figsize=(12, 6))
sns.barplot(x="CAG",y="ReadCount", data=df, hue="source")
xticks = plt.gca().get_xticks()
plt.xticks(ticks=xticks[::5],rotation=90)
plt.tight_layout()
plt.savefig(f"{output}")
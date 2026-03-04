import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import csv

plt.style.use('seaborn-v0_8-paper')
matplotlib.use("pgf")
matplotlib.rcParams.update({
    "pgf.texsystem": "pdflatex",
    'font.family': 'serif',
    'text.usetex': True,
    'pgf.rcfonts': False,
})
LATEX_SIZE = 9
plt.rc('font', size=LATEX_SIZE)          # controls default text sizes
plt.rc('axes', titlesize=LATEX_SIZE)     # fontsize of the axes title
plt.rc('axes', labelsize=LATEX_SIZE)    # fontsize of the x and y labels
plt.rc('xtick', labelsize=LATEX_SIZE)    # fontsize of the tick labels
plt.rc('ytick', labelsize=LATEX_SIZE)    # fontsize of the tick labels
plt.rc('legend', fontsize=LATEX_SIZE)    # legend fontsize
plt.rc('figure', titlesize=LATEX_SIZE)  # fontsize of the figure title

cm = 1/2.54
width = 8.4*cm
height = (8.4/8.4) * width

fig, axs_obj = plt.subplots(1, 1, figsize=[width, height])
axs_obj.grid(True, linestyle=":", linewidth=0.5)
axs_obj.set_xlabel('iteration')
axs_obj.set_ylabel(r'objective change $[\%]$')


# csv file name
filename = "Optimization_Results/optimization_log.csv"

# initializing the titles and rows list
fields = []
rows = []

# reading csv file
with open(filename, 'r') as csvfile:
    # creating a csv reader object
    csvreader = csv.reader(csvfile)

    # extracting field names through first row
    fields = next(csvreader)

    # extracting each data row one by one
    for row in csvreader:
        rows.append(row)

    # get total number of rows
    print("Total no. of rows: %d" % (csvreader.line_num))

num_iter = csvreader.line_num - 1
iterations = np.zeros(num_iter)
total_objective = np.zeros(num_iter)
for i, row in enumerate(rows):
    # parsing each column of a row
    # for col in row:
    #     print("%10s" % col, end=" "),
    # gather data
    iterations[i] = row[0]
    total_objective[i] = float(row[2]) #* 100

# plt.rc('text', usetex=True)
# plt.rcParams['text.usetex'] = True
# plt.rc('font', family='serif')

# fig = plt.figure(figsize=(4,2), constrained_layout=True)

# font = {'family': 'Computer Modern',
#         'weight': 'normal',
#         'size': 12,
#         }

max_iter = 300
# plt.plot(iterations[:max_iter], total_objective[:max_iter])
axs_obj.plot(total_objective[:max_iter], linewidth=1.0, color="black")
axs_obj.set_ylim(-105,5)
#axs_obj.set_xlim(-5,205)

# plt.xlabel("Iterations", fontdict=font)
# plt.ylabel("Objective", fontdict=font)

# plt.show()
fig.tight_layout()
plt.savefig("shapeOptPlateTestAdam04-02-2026.pdf", format='pdf')
plt.close(fig)

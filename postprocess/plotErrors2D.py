# -*- coding: utf-8 -*-
from utils import parseMatrix, plotCell, relativeError
import matplotlib.pyplot as plt
from matplotlib import rc

plt.close('all')
rc('font',**{'family':'serif','serif':['Palatino']})
rc('text', usetex=True)


# The outputs of examples/2D_BIBLIS/biblis_SP{1,3,5}.prm, as run_examples.sh
# writes them from the repository root
problem = '2D_BIBLIS_ErrorSP1'
#problem = '2D_BIBLIS_ErrorSP3'


if problem == '2D_BIBLIS_ErrorSP1':
    filename_1 = '../examples/2D_BIBLIS/output/biblis_SP1.out'
    filename_r = '../examples/2D_BIBLIS/output/biblis_SP5.out'
    n_lines    = 17
elif problem == '2D_BIBLIS_ErrorSP3':
    filename_1 = '../examples/2D_BIBLIS/output/biblis_SP3.out'
    filename_r = '../examples/2D_BIBLIS/output/biblis_SP5.out'
    n_lines    = 17
else:
    print('ERROR! Set a valid problem ')
    assert False


# Get Power per cell
power_1 = parseMatrix(filename_1, 'Power', n_lines)
power_r = parseMatrix(filename_r, 'Power', n_lines)

rel_error = relativeError(power_1, power_r)
fig, ax, cbar = plotCell(rel_error)

plt.axis('off')
cbar.set_label('Relative Error (\%)', size=16,  labelpad=12)
plt.savefig(problem + '.pdf')
from cProfile import label
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy import constants
import numpy as np

c = constants.c

########### Load DataSet ############
file_name = 'refractive index data '
# data = pd.read_csv(file_name+'InGaAsP.txt')
data = pd.read_csv(file_name+'nitride Si_r.csv')
# print(data.frequency)
# print(np.sqrt(data.n_eff))
ref_index = data.n
wavelength = data.Wavelength
# print(wavelength)

########### Sellmeier fit ############
def Sellm(lamb, b1, c1, b2, c2, b3, c3):
    return np.sqrt(1 + b1*lamb**2/(lamb**2-c1) + b2*lamb**2/(lamb**2-c2) + b3*lamb**2/(lamb**2-c3))
# def Sellm(lamb, b1, c1):
#     return np.sqrt(1 + b1*lamb**2/(lamb**2-c1))

popt, pcov = curve_fit(Sellm, wavelength, ref_index, p0=[1, 10, 1, 10, 1, 1])
print(popt)

########### Plot ############
plt.plot(wavelength*1e-9, ref_index, 'o')
# plt.plot(wavelength*1e-9, Sellm(wavelength*1e-9, 0.59, 50277.4279*1e-18, 1, 27279.0026*1e-18))
plt.plot(wavelength*1e-9, Sellm(wavelength*1e-9, popt[0], popt[1]*1e-18, popt[2], popt[3]*1e-18, popt[4], popt[5]*1e-18))
plt.xlabel('Wavelength (m)')
plt.ylabel('n')
# plt.legend()
# plt.savefig('neff.pdf')
plt.show()


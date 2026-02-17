from cProfile import label
import pandas as pd
import matplotlib.pyplot as plt
# from scipy.optimize import curve_fit
import numpy as np
import scipy

R_vec = [200, 400]
h1_vec = [400, 500, 600, 800]
h2_vec = [400, 500, 600, 800]
w1_vec = [400, 600]
w2_vec = [800, 900, 1000]

det = np.arange(0.0, 850, 10) # [nm]
lamb_i = 1550 # [nm]
lamb_p = lamb_i-det # [nm]
D1 = np.zeros((len(det), len(w1_vec)))
D2 = np.zeros((len(det), len(w1_vec)))
D3 = np.zeros((len(det), len(w1_vec)))

for ind2, w1 in enumerate(w1_vec):
    R = R_vec[1]
    h1 = h1_vec[2]
    h2 = h1_vec[3]
    w2 = w2_vec[2]
    ########### Load DataSet ############
    file_name = f'Dispersion_R_{R}_h1_{h1}_h2_{h2}_w1_{w1}_w2_{w2}'
    # file_name = f'Dispersion_single_R_{R}_h2_800_w2_{w2}'
    data = pd.read_csv(file_name+f'_broad.csv', skiprows=4)
    data = data.rename(columns={'% lambda0r': 'lambda0r', 'abs(emw.neff) (1)': 'Effective_mode_index', 'We_core/We_all (1)': 'ratio'})
    c = scipy.constants.c
    R = R*1e-6   # radius in m

    ########### check if the data is properly imported ###########
    # print(data)
    # print(data.lambda0r)
    # print(data.ratio)
    # data.plot(kind = 'scatter', x='lambda0r', y='Effective_mode_index')
    # plt.show()

    ########### remove fake modes ###########
    data = data.drop(data[data.ratio<0.3].index).reset_index(drop=True)
    # data.plot(kind = 'scatter', x='lambda0r', y='Effective_mode_index')
    # plt.show()

    ########### separate modes ###########
    ind = data.lambda0r.duplicated(keep='last')
    lamb = data.lambda0r.drop_duplicates()
    neff_1 = data.Effective_mode_index[np.invert(ind)].reset_index(drop=True)
    neff_2 = data.Effective_mode_index[lamb.index].reset_index(drop=True)
    print(neff_2)
    lamb = lamb.reset_index(drop=True)
    freq = c/lamb
    n_mode = neff_1*R/lamb
    # beta = 2*np.pi*R*data.Effective_mode_index/lamb

    # ########### Plot data ############
    # plt.plot(lamb, neff_1, 'o', label='sim')
    # plt.plot(lamb, neff_2, 'o', label='sim')
    # plt.show()

    ########### Interpolation ############
    span = 100 # [nm]
    step = 5 # [nm]
    lamb_center = 1550 # [nm]
    freq_center = c*1e9/lamb_center # [Hz]
    fit_range = np.arange(-span/2, span/2+step, step)  # [nm].
    center_ind = np.where(fit_range==0)[0][0]
    lamb_interp = (lamb_center-fit_range)*1e-9  # [m], decreasing values
    freq_interp = c/lamb_interp - freq_center # [Hz]
    m_interp = np.interp(freq_interp*2*np.pi, (np.flip(freq)-freq_center)*2*np.pi, np.flip(n_mode))
    # print(m_interp[center_ind])

    # ########### Plot to check interpolation ############
    # plt.plot((freq-freq_center)*2*np.pi, n_mode, 'o', label='sim')
    # plt.plot(freq_interp*2*np.pi, m_interp, '*', label='interp')
    # plt.show()

    ########### Polynomial fit ############
    fit = np.polynomial.polynomial.polyfit(m_interp-m_interp[center_ind], freq_interp*2*np.pi, 5)

    print("D1 = " + str(fit[1]*1e-12) + "THz")
    print("D2 = " + str(2*fit[2]*1e-9) + "GHz")
    print("D3 = " + str(6*fit[3]*1e-6) + "MHz")
    print("D4 = " + str(24*fit[4]*1e-3) + "KHz")


    ########### Plot to check the fit ############
    # plt.plot(beta-beta_interp[center_ind], (freq-freq_center)*2*np.pi)
    # plt.plot(beta-beta_interp[center_ind], fit[0]+fit[1]*(beta-beta_interp[center_ind]))

    # plt.xlabel('Relative mode number')
    # plt.ylabel('Frequency diff (Hz)')
    # plt.show()

    # plt.plot(betaTM-beta_interpTM[center_ind], (freq-freq_center)*2*np.pi)
    # plt.plot(betaTM-beta_interpTM[center_ind], fit2[0]+fit2[1]*(betaTM-beta_interpTM[center_ind]))

    # plt.xlabel('Relative mode number')
    # plt.ylabel('Frequency diff (Hz)')
    # plt.show()

    ########### Plot ############
    plt.plot(n_mode-m_interp[center_ind], (freq-freq_center)*2*np.pi-fit[0]-fit[1]*(n_mode-m_interp[center_ind]))
    plt.plot(n_mode-m_interp[center_ind], fit[2]*(n_mode-m_interp[center_ind])**2+fit[3]*(n_mode-m_interp[center_ind])**3)

    plt.xlabel('Relative mode number')
    plt.ylabel('Residual dispersion')
    # plt.legend()
    # # plt.savefig('neff.pdf')
    plt.show()

    ########### Repeat the process changing the central wavelength ############
    
    for ind, lamp in enumerate(lamb_p):
        ########### Interpolation ############
        span = 100 # [nm]
        step = 5 # [nm]
        lamb_center = lamp # [nm]
        freq_center = c*1e9/lamb_center # [Hz]
        fit_range = np.arange(-span/2, span/2+step, step)  # [nm].
        center_ind = np.where(fit_range==0)[0][0]
        lamb_interp = (lamb_center-fit_range)*1e-9  # [m], decreasing values
        freq_interp = c/lamb_interp - freq_center # [Hz]
        # print(np.diff(freq_interp))
        m_interp = np.interp(freq_interp*2*np.pi, (np.flip(freq)-freq_center)*2*np.pi, np.flip(n_mode))
        # vg_interp = np.interp(freq_interp*2*np.pi, (np.flip(freq)-freq_center)*2*np.pi, np.flip(dataTE.vg))

        ########### Polynomial fit ############
        fit = np.polynomial.polynomial.polyfit(m_interp-m_interp[center_ind], freq_interp*2*np.pi, 5)
        D2[ind, ind2] = 2*fit[2]*1e-9
        D3[ind, ind2] = 6*fit[3]
        D1[ind, ind2] = fit[1]
        # vgp[ind] = vg_interp[center_ind]
        # plt.plot(n_mode-m_interp[center_ind], (freq-freq_center)*2*np.pi-fit[0]-fit[1]*(n_mode-m_interp[center_ind]))
        # plt.plot(n_mode-m_interp[center_ind], fit[2]*(n_mode-m_interp[center_ind])**2+fit[3]*(n_mode-m_interp[center_ind])**3)

        # plt.xlabel('Relative mode number')
        # plt.ylabel('Residual dispersion')
        # # plt.legend()
        # # # plt.savefig('neff.pdf')
        # plt.show()

########### Plot dispersion ############
print(D2)
R = R_vec[1]
plt.plot(lamb_p, D2, 'o')

plt.xlabel('Wavelength (nm)')
plt.ylabel('D_2 (GHz)')
plt.legend(["w1 = 400", "w1 = 600"])
# plt.legend(["4", "6", "7", "8", "9", "10", "11"])
plt.ylim((-1.0, 0.15))
plt.title(f'Dispersion R_{R}, h2_800, w2_{w2}')
plt.savefig(f'Dispersion_R_{R}_h2_800_w2_{w2}_broad.png')
plt.show()
               
    # ########### Save dispersion data ############
    # # beta_interp_p = np.interp(c*1e9/lamb_p, np.flip(freq), np.flip(beta))
    # # beta_interp_i = np.interp(c*1e9/lamb_i, np.flip(freq), np.flip(beta))
    # # # scipy.io.savemat('Disp5.mat', dict(detuning=det, groupVelocityPump=vgp, dispersionPump=beta2p, dispersionPump3=beta3p, dispersionPump4=beta4p, groupVelocityIdler=vgi, dispersionIdler=beta2i, dispersionIdler3=beta3i, dispersionIdler4=beta4i, betaPump=beta_interp_p, betaIdler=beta_interp_i))

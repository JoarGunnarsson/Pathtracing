import csv

import matplotlib.pyplot as plt
import numpy as np
import scipy.fft as fft
import scipy.integrate as integrate
from utils import PROJECT_PATH

IRRADIANCE_MAP_FILE_PATH = PROJECT_PATH / "maps/irr.dat"
CIE_DATA_FILE_PATH = PROJECT_PATH / "python_utils/CIE_xyz_1931_2deg.csv"


def get_CIE():
    wavelengths = []
    s_x, s_y, s_z = [], [], []
    with open(CIE_DATA_FILE_PATH) as f:
        reader = csv.reader(f)
        for row in reader:
            wavelengths.append(int(row[0]))
            s_x.append(float(row[1]))
            s_y.append(float(row[2]))
            s_z.append(float(row[3]))

    return wavelengths, s_x, s_y, s_z


def plot_sensitivity(wavelengths, s_x, s_y, s_z):
    plt.scatter(wavelengths, s_z)
    plt.scatter(wavelengths, s_x)
    plt.scatter(wavelengths, s_y)
    plt.legend(["Blue (Z)", "Red (X)", "Green (Y)"])
    plt.show()


def plot_scaled_sensitivity(v, S_x, S_y, S_z):
    plt.scatter(v, S_z)
    plt.scatter(v, S_x)
    plt.scatter(v, S_y)
    plt.legend(["Blue (Z)", "Red (X)", "Green (Y)"])
    plt.show()


def plot_fourier_modulus(fourier_freq, f_x, f_y, f_z):
    plt.scatter(fourier_freq, np.absolute(f_x))
    plt.scatter(fourier_freq, np.absolute(f_y))
    plt.scatter(fourier_freq, np.absolute(f_z))
    plt.legend(["Blue (Z)", "Red (X)", "Green (Y)"])
    plt.show()


def test():
    wavelengths, s_x, s_y, s_z = get_CIE()

    wavelengths = np.array(wavelengths) * 10**-9
    interp_wavelengths = np.linspace(wavelengths[0], wavelengths[-1], len(wavelengths))
    s_x = np.interp(interp_wavelengths, wavelengths, s_x)
    s_y = np.interp(interp_wavelengths, wavelengths, s_y)
    s_z = np.interp(interp_wavelengths, wavelengths, s_z)
    wavelengths = interp_wavelengths

    # plot_sensitivity(wavelengths, s_x, s_y, s_z)

    s_x = s_x / (integrate.simpson(s_x, wavelengths))
    s_y = s_y / (integrate.simpson(s_y, wavelengths))
    s_z = s_z / (integrate.simpson(s_z, wavelengths))

    v = 1 / wavelengths

    v = v[::-1]
    s_x = s_x[::-1]
    s_y = s_y[::-1]
    s_z = s_z[::-1]

    interp_v = np.linspace(v[0], v[-1], len(v))
    s_x = np.interp(interp_v, v, s_x)
    s_y = np.interp(interp_v, v, s_y)
    s_z = np.interp(interp_v, v, s_z)
    v = interp_v

    S_x = s_x / (v**2)
    S_y = s_y / (v**2)
    S_z = s_z / (v**2)

    # plot_scaled_sensitivity(v, S_x, S_y, S_z)

    N = len(wavelengths)
    N_pad = N * 50

    S_x = np.hstack(
        (
            np.zeros(
                N_pad,
            ),
            S_x,
        )
    )
    S_y = np.hstack(
        (
            np.zeros(
                N_pad,
            ),
            S_y,
        )
    )
    S_z = np.hstack(
        (
            np.zeros(
                N_pad,
            ),
            S_z,
        )
    )
    N = len(S_x)
    dv = v[1] - v[0]
    fourier_freq = (fft.fftshift(fft.fftfreq(N, d=dv)) * 2 * np.pi)[N // 2 :]

    f_x = fft.fftshift(fft.fft(S_x) * dv)[N // 2 :]
    f_y = fft.fftshift(fft.fft(S_y) * dv)[N // 2 :]
    f_z = fft.fftshift(fft.fft(S_z) * dv)[N // 2 :]

    # plot_fourier_modulus(fourier_freq, f_x, f_y, f_z)

    new_N = 512
    fourier_freq = fourier_freq[:new_N]
    f_x = f_x[:new_N]
    f_y = f_y[:new_N]
    f_z = f_z[:new_N]

    real = np.vstack((np.real(f_x), np.real(f_y), np.real(f_z))).T
    imaginary = np.vstack((np.imag(f_x), np.imag(f_y), np.imag(f_z))).T

    prefix_array = np.array([len(f_x) + 1, 2, 3])
    x_axis_data_array = np.array([fourier_freq[-1], len(f_x), 0])

    metadata_padding_array = np.array([0, 0, 0])
    colour_data = np.vstack((prefix_array, x_axis_data_array, real, metadata_padding_array, imaginary))

    colour_data.tofile(IRRADIANCE_MAP_FILE_PATH, sep="")


if __name__ == "__main__":
    test()

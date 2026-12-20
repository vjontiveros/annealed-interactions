"""Stochastic GLV with annealed interactions, for S interacting species plus Nextra non-interacting
("extra") species. Usage:  python simulations_Nspecies_Dynamical_extra_species.py config_Nspecies_Dynamical.yaml

Model:
    dx_i = x_i [ r - T - x_i + (mu/S) sum_{j!=i} x_j ] dt + x_i sqrt( 2 T + (sigma^2/S) sum_{j!=i} x_j^2 ) o dW_i,
with T = sigma_env^2. The self-regulation is -x_i and the interaction sums exclude the species itself.
mu and sigma_int are per-pair parameters (mu = S E[a_ij], sigma_int^2 = S Var[a_ij]). With finite S the
estimator returns the effective parameters mu/kappa and sigma_int sqrt(1 - 1/S)/kappa, with
kappa = 1 + mu/S. To simulate a community whose estimates are (mu_hat, sigma_int_hat),
invert exactly: mu = mu_hat k, sigma_int = sigma_int_hat k / sqrt(1 - 1/S), with k = 1/(1 - mu_hat/S).

Option for the synthetic test of the core criterion (the default gives the model above):
    sigma2_common (default 0): a noise common to all the S interacting species, x_i sqrt(sigma2_common) dW_0 with
        the same convention as the environmental noise (Ito in x: sqrt(sigma2_common) dW_0 and drift
        -sigma2_common/2 in log x), i.e. variance sigma2_common per unit time of log x. The extra species do not
        receive it. With sigma2_common = 0 the output is identical to the model without it.

Option for the check of the effective process of a species with finite S (analyses/finite_S.py; the default gives the
model above):
    interaction_noise (default 'species'): with 'mean', every interacting species receives, at all times, the
        interaction noise averaged over species in the stationary state of the community of S species,
        sigma^2 (1 - 1/S) Sigma_S, instead of (sigma^2/S) sum_{j!=i} x_j^2, with Sigma_S = 2 M (M + T/kappa)/(2 - zeta_2),
        M = (r - T)/(1 - mu (1 - 1/S)), kappa = 1 + mu/S and zeta_2 = sigma^2 (1 - 1/S) M/kappa (SM, Sec. S6.1). It is
        the noise of the effective process of one species; it does not depend on x, so the Ito and Stratonovich
        readings coincide. The random numbers drawn are the same as with 'species'.

Output: one file per realization, Sim_<i>_Temp_..._N_<S>_extra_<Nextra>.txt.gz, with a row per census
(the first after the burn-in) and columns: time, the S abundances, the Nextra extra abundances.
"""
import numpy as np
import yaml
import os, sys

def load_yaml_config(file_path):
    try:
        with open(file_path, 'r') as file:
            config = yaml.safe_load(file)
        return config
    except FileNotFoundError:
        print(f"Error: File not found at {file_path}")
        return None
    except yaml.YAMLError as exc:
        print(f"Error reading YAML file: {exc}")
        return None

config = load_yaml_config(sys.argv[1])
print(config)
#Fixed parameters
dt = config.get('dt',0.01)            # integration step (and census interval = dt*Nprint)
Nspecies = config.get('Nspecies',50)
Nextra = config.get('Nextra',20)
r = config.get('r',1.0)
mu = config.get('mu',0.0)
sigma = np.sqrt(config.get('sigma2_int',0.1**2))
Nreal = config.get('Nreal',1)
Nprint = config.get('Nprint',1)       # integration steps between censuses
Nsteps = config.get('Nsteps',1)       # number of censuses after the first one
sigma_env2 = config.get('sigma2_env',0.1)
Temps = np.atleast_1d(sigma_env2)     # T = sigma_env^2 (one value or a list)
muG = config.get('mu_extra',1.e-3)    # Desired mean for the extra species
sigma2G = config.get('sigma2_extra',1.e-4) # Desired variance for the extra species
newpath = config.get('path','output_simulations') #Directory
x0_cfg = config.get('x0', 'stationary')   # 'stationary', a number or a list of Nspecies values
burn_in = config.get('burn_in', 'auto')   # time before the first census; 'auto': 5/M (stationary start) or 0
rng = np.random.default_rng(config.get('seed', None))
fmt = config.get('fmt', '%.18e')            # number format of the output files
sigma2_common = float(config.get('sigma2_common', 0.0))   # common noise of the interacting species (core test)
interaction_noise = config.get('interaction_noise', 'species')   # 'species' (the model) or 'mean' (finite-S check)
if interaction_noise not in ('species', 'mean'):
    raise ValueError("interaction_noise must be 'species' or 'mean'")
# Compute shape (k) and scale (theta)
kG = muG**2 / sigma2G
thetaG = sigma2G / muG

#Drift and noise coefficient of u = log x (sums over j != i: total minus own term, O(S))
def drift_log(x, T):
    return r - T - x + mu / Nspecies * (x.sum(axis=-1, keepdims=True) - x)

def mean_noise_log(T):
    """Noise coefficient of log x of the effective process with finite S (interaction_noise = 'mean'):
    sqrt(2 T + sigma^2 (1 - 1/S) Sigma_S), the interaction noise averaged over species in the stationary state."""
    kap = 1 + mu / Nspecies
    M = (r - T) / (1 - mu * (1 - 1 / Nspecies))
    z2 = sigma**2 * (1 - 1 / Nspecies) * M / kap
    Sig = 2 * M * (M + T / kap) / (2 - z2)
    return np.sqrt(2 * T + sigma**2 * (1 - 1 / Nspecies) * Sig)

def noise_log(x, T):
    if interaction_noise == 'mean':
        return np.full(x.shape, mean_noise_log(T))
    x2 = x * x
    return np.sqrt(2 * T + sigma**2 / Nspecies * (x2.sum(axis=-1, keepdims=True) - x2))

def heun_log(u, T, h):
    dW = rng.normal(0.0, np.sqrt(h), u.shape)
    x = np.exp(u)
    a0, b0 = drift_log(x, T), noise_log(x, T)
    if sigma2_common > 0:                            # common noise: the same increment for all the species
        c = np.sqrt(sigma2_common) * rng.normal(0.0, np.sqrt(h), u.shape[:-1] + (1,)) - 0.5 * sigma2_common * h
    else:
        c = 0.0
    xp = np.exp(u + a0 * h + b0 * dW + c)
    return u + 0.5 * (a0 + drift_log(xp, T)) * h + 0.5 * (b0 + noise_log(xp, T)) * dW + c

def initial_condition(T):
    """(Nreal, Nspecies) initial abundances and burn-in time."""
    if isinstance(x0_cfg, str):
        if x0_cfg != 'stationary':
            raise ValueError("x0 must be 'stationary', a number or a list of Nspecies values")
        M = (r - T) / (1 - mu)                       # DMFT stationary state (S -> infinity)
        if M <= 0 or sigma**2 * M >= 2:
            raise ValueError(f"no stationary Gamma SAD for T = {T}: use a numeric x0")
        Sig = 2 * M * (M + T) / (2 - sigma**2 * M)
        theta = T + 0.5 * sigma**2 * Sig
        x = rng.gamma(M / theta, theta, size=(Nreal, Nspecies))
        tb = 5 / M if burn_in == 'auto' else float(burn_in)
    else:
        x = np.broadcast_to(np.asarray(x0_cfg, float), (Nreal, Nspecies)).copy()
        tb = 0.0 if burn_in == 'auto' else float(burn_in)
    return x, tb

if not os.path.exists(newpath):
    os.makedirs(newpath)

times = np.arange(Nsteps + 1) * dt * Nprint
for T in Temps:
    print(T)
    x, tb = initial_condition(T)
    u = np.log(x)
    out = np.empty((Nreal, Nsteps + 1, Nspecies))
    with np.errstate(over="ignore", invalid="ignore"):
        for _ in range(int(round(tb / dt))):         # burn-in
            u = heun_log(u, T, dt)
        out[:, 0] = np.exp(u)
        for n in range(1, Nsteps + 1):
            for _ in range(Nprint):
                u = heun_log(u, T, dt)
            out[:, n] = np.exp(u)
    for i in range(Nreal):
        # Extra species: a new Gamma sample at each census
        samples_extra = rng.gamma(shape=kG, scale=thetaG, size=(Nsteps + 1, Nextra))
        to_print_list = np.column_stack([times, out[i], samples_extra])
        np.savetxt(newpath+'/Sim_{ii:d}_Temp_{TT:.2f}_mu_{mu:.2f}_sigma_{sigma:.2f}_N_{Nspecies:d}_extra_{Nextra:d}.txt.gz'.format(ii=i,TT=T,Nspecies=Nspecies,mu=mu,sigma=sigma,Nextra=Nextra),to_print_list,fmt=fmt)

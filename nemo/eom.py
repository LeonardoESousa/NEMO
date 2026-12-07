import re

import numpy as np
import nemo.parser

##SOME CONSTANTS##############################################
HBAR_J      = nemo.parser.HBAR_J # J s
MASS_E      = nemo.parser.MASS_E # kg
E_CHARGE    = nemo.parser.E_CHARGE # C
###############################################################


def extract_chi(filename, *, return_dipoles=False):
    """Estimate χ in eV from permanent dipoles in a single PCM job."""
    with open(filename, encoding="utf-8") as file:
        content = file.read()

    number = r"([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?)"
    xyz_au = rf"^\s*Dipole moment \(a\.u\.\):[^\n]*?\(X\s+{number},\s*Y\s+{number},\s*Z\s+{number}\)"
    xyz_debye = rf"Dipole Moment \(Debye\)\s+X\s+{number}\s+Y\s+{number}\s+Z\s+{number}"
    au_to_debye = 2.541746

    def vector(components):
        return np.array([float(value.upper().replace("D", "E")) for value in components])

    sections = re.split(r"Solving for EOMEE-CCSD \S+ (singlet|triplet) states\.", content)
    reference = sections[0].partition("Reference state properties")[2]
    ground = re.search(xyz_au, reference, re.MULTILINE)
    if ground is not None:
        ground_dipole = vector(ground.groups()) * au_to_debye
    else:
        ground = re.search(xyz_debye, content)
        if ground is None:
            raise ValueError(f"{filename}: missing permanent ground-state dipole components.")
        ground_dipole = vector(ground.groups())

    area = re.search(r"Molecular Surface Area\s*=\s*" + number, content)
    surface_area = float(area[1].upper().replace("D", "E")) if area else 0.
    if surface_area <= 0 or not np.isfinite(surface_area):
        raise ValueError(f"{filename}: missing or invalid PCM cavity surface area.")

    dipoles = {"singlet": [], "triplet": []}
    for spin, section in zip(sections[1::2], sections[2::2]):
        dipoles[spin].extend(vector(components) * au_to_debye
                             for components in re.findall(xyz_au, section, re.MULTILINE))
    changes = tuple(np.asarray(dipoles[spin]).reshape(-1, 3) - ground_dipole
                    for spin in ("singlet", "triplet"))
    radius_m = np.sqrt(surface_area / (4 * np.pi)) * 1e-10
    # The conductor-limit dipole energy sets the coefficient of NEMO's α.
    debye_to_coulomb_meters = 3.33564e-30
    prefactor = debye_to_coulomb_meters**2 / (
        8 * np.pi * nemo.parser.EPSILON_0 * radius_m**3 * E_CHARGE
    )
    chi = tuple((prefactor * np.sum(change**2, axis=1)).tolist() for change in changes)
    return chi + changes if return_dipoles else chi



##GETS ENERGIES AND OSCS FOR Sn AND Tn STATES##################################
def pega_energias(file, *, return_dipoles=False):
    with open(file, "r", encoding="utf-8") as log_file:
        fetch_osc = False
        energies, spins, oscs, double = [], [], [], []
        spin = 'Singlet'
        for line in log_file:
            if "Solving for EOMEE-CCSD A triplet states." in line:
                spin = 'Triplet'
            elif "State A: ccsd: 0/A" in line:
                fetch_osc = True
            elif "Solute Internal Energy" in line:
                sol_int = float(line.split()[5])
            elif "Total Free Energy" in line:
                total_free = float(line.split()[9])
            elif "Excitation energy" in line:
                energies.append(float(line.split()[8]))
                spins.append(spin)
            #elif "R2^2" in line:
            #    double.append(float(line.split()[8]))
            elif "Oscillator strength (a.u.):" in line and fetch_osc:
                oscs.append(float(line.split()[-1]))
                fetch_osc = False
            elif "Total energy in the final basis set" in line:
                line = line.split()
        singlets = np.array(
            [energies[i] for i in range(len(energies)) if spins[i] == "Singlet"]
        )
        #double_s = np.array([double[i] for i in range(len(double)) if spins[i] == "Singlet"])
        chi_s, chi_t, dmu_s, dmu_t = extract_chi(file, return_dipoles=True)
        oscs = np.array(
            [oscs[i] for i in range(len(energies)) if spins[i] == "Singlet"]
        )
        triplets = np.array(
            [energies[i] for i in range(len(energies)) if spins[i] == "Triplet"]
        )
        if len(chi_s) != len(singlets) or len(chi_t) != len(triplets):
            raise ValueError(f"{file}: missing EOM-CCSD permanent dipoles for one or more roots.")
        #double_t = np.array([double[i] for i in range(len(double)) if spins[i] == "Triplet"])

        oscs = np.array([x for _, x in zip(singlets, oscs)])

        y_s = np.zeros(len(singlets))
        y_t = np.zeros(len(triplets))
        result = (
            singlets,
            triplets,
            oscs,
            np.asarray(chi_s),
            np.asarray(chi_t),
            (sol_int - total_free) * 27.2114,
            y_s,
            y_t,
        )
        return result + (dmu_s, dmu_t) if return_dipoles else result
    
#########################################################################################

##GETS SOC BETWEEN Sn STATE AND TRIPLETS#################################################
def pega_soc_singlet(file, n_state):
    socs = []
    n_state += 1
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch_A, catch_B, catch_C = False, False, False
        for line in log_file:
            if "State A:" in line:
                catch_A = "eomee_ccsd/rhfref/singlets:" in line and line.split()[-1] == f'{n_state}/A'
                catch_B, catch_C = False, False
            elif "State B: eomee_ccsd/rhfref/triplets:" in line:                    
                catch_B = True
            elif catch_A and catch_B and "Arithmetically averaged transition SO matrices" in line:
                catch_C = True
            elif catch_A and catch_B and catch_C and "SOCC = " in line:
                socs.append(float(line.split()[2]))
                catch_A, catch_B, catch_C = False, False, False
    socs = np.array(socs)
    return socs[np.newaxis, :] * 0.12398 / 1000

#########################################################################################


##GETS SOC BETWEEN Tn STATE AND SINGLETS#################################################
def pega_soc_triplet(file, n_state):
    socs = []
    n_state += 1
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch_A, catch_B, catch_C = False, False, False
        for line in log_file:
            if "State B: eomee_ccsd/rhfref/triplets:" in line and line.split()[-1] == f'{n_state}/A':
                catch_A = True
            elif "State A: eomee_ccsd/rhfref/singlets:" in line:                    
                catch_B = True
                catch_A = False
            elif catch_A and catch_B and "Arithmetically averaged transition SO matrices" in line:
                catch_C = True
            elif catch_A and catch_B and catch_C and "SOCC = " in line:
                socs.append(float(line.split()[2]))
                catch_A, catch_B, catch_C = False, False, False
    socs = np.array(socs)
    return socs[np.newaxis, :] * 0.12398 / 1000


#########################################################################################

##GETS SOC BETWEEN Tn STATE AND S0#######################################################
def pega_soc_ground(file, n_state):
    socs = []
    n_state += 1
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch_A, catch_B, catch_C = False, False, False
        for line in log_file:
            if "State A: ccsd: 0/A" in line:
                catch_A = True
                catch_B = False
            elif catch_A and "State B: eomee_ccsd/rhfref/triplets:" in line and line.split()[-1] == f'{n_state}/A':
                catch_B = True
            elif catch_A and "State B: eomee_ccsd/rhfref/triplets:" in line and line.split()[-1] != f'{n_state}/A':
                catch_A = False
            elif catch_A and catch_B and "Arithmetically averaged transition SO matrices" in line:
                catch_C = True
            elif catch_A and catch_B and catch_C and "SOCC = " in line:
                socs.append(float(line.split()[2]))
                catch_A, catch_B, catch_C = False, False, False
    socs = np.array(socs)
    #socs = socs[order_t]
    return socs[np.newaxis, :] * 0.12398 / 1000

#########################################################################################

def pega_soc_triplet_triplet(file, n_state):
    #temporary fix since triplet-triplet socs are not used yet 
    triplets = pega_energias("Geometries/" + file)[1]
    return np.zeros((1, len(triplets)-1))

##DECIDES WHICH FUNCTION TO USE IN ORDER TO GET SOCS#####################################
def avg_socs(files, tipo, n_state, nstates=None):
    col = nstates
    if tipo == "singlet":
        pega_soc = pega_soc_singlet
    elif tipo == "triplet":
        pega_soc = pega_soc_triplet
    elif tipo == "ground":
        pega_soc = pega_soc_ground   
    elif tipo == "tts":
        pega_soc = pega_soc_triplet_triplet
    for file in files:
        socs = pega_soc(file, n_state)
        if nstates is not None and socs.shape[1] < nstates:
            raise ValueError(
                f"{file}: missing SOC targets for {tipo} root {n_state + 1}; "
                f"expected {nstates}, found {socs.shape[1]}."
            )
        socs = socs[:, :col]
        try:
            socs = socs[:, :col]
            total_socs = np.vstack((total_socs, socs))
        except NameError:
            col = socs.shape[1]
            total_socs = socs
    return total_socs


#########################################################################################

##GETS TRANSITION DIPOLE MOMENTS#########################################################
def pega_dipolos(file, ind, frase, state):
    dipoles = np.zeros((1, 1))
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        dip = False
        for line in log_file:
            if frase in line:
                dip = True
            elif dip and "--" not in line:
                line = line.split()
                if line[0] == str(ind[state]):
                    dipole_line = [float(line[i]) for i in range(1, len(line))]
                    dipole_line = np.array([dipole_line])
                    try:
                        dipoles = np.vstack((dipoles, dipole_line))
                    except (NameError,ValueError):
                        dipoles = np.zeros((1, len(line) - 1))
                        dipoles = np.vstack((dipoles, dipole_line))
                elif line[1] == str(ind[state]) and int(line[0]) < int(line[1]):
                    dipole_line = [float(line[0])]
                    extra_line = [float(line[i]) for i in range(2, len(line))]
                    dipole_line.extend(extra_line)
                    dipole_line = np.array([dipole_line])
                    try:
                        dipoles = np.vstack((dipoles, dipole_line))
                    except (NameError,ValueError):
                        dipoles = np.zeros((1, len(line) - 1))
                        dipoles = np.vstack((dipoles, dipole_line))
            elif np.shape(dipoles)[0] > 1 and "---" in line:
                dip = False
    dipoles = dipoles[1:, :]
    muf = np.zeros((1, 3))
    ind = np.array(ind).astype(float)
    col = np.shape(dipoles)[1]
    if col > 4:
        for i in ind:
            index = np.where(dipoles[:, 0] == i)
            try:
                index = index[0][0]
                stack = dipoles[index, 1:-1]
                muf = np.vstack((muf, stack))
            except IndexError:
                pass
        muf = muf[1:, :]
    else:
        muf = dipoles
    return muf


#########################################################################################

##CALCULATES TRANSITION DIPOLE MOMENTS FOR Tn TO S0 TRANSITIONS##########################
def moment(file, ess, ets, dipss, dipts, n_triplet):
    # Conversion factor between a.u. = e*bohr to SI
    conversion = 8.4783533e-30
    ess = np.array(ess)
    ets = np.array(ets)
    ess = np.insert(ess, 0, 0)
    moments = []
    for mqn in ["1", "-1", "0"]:
        socst1 = soc_t1(file, mqn, n_triplet)
        socss0 = soc_s0(file, mqn)
        socst1 = np.vstack((socss0[n_triplet, :], socst1))
        # Conjugate to get <S0|H|T1>
        socst1[0] = socst1[0].conjugate()
        # Now conjugate socst1
        socst1 = socst1.conjugate()
        ess = ess[: np.shape(socst1)[0]]
        if 0 in ets[n_triplet] - ess:
            return 0
        for i in [0, 1, 2]:
            part_1 = (socss0[:, 0] / (0 - ets)) * dipts[:, i]
            part_1 = np.sum(part_1)
            part_2 = (socst1[:, 0] / (ets[n_triplet] - ess)) * dipss[:, i]
            part_2 = np.sum(part_2)
            complex_dipole = part_1 + part_2
            # append magnitude squared
            moments.append((complex_dipole * complex_dipole.conjugate()).real)

    moments = np.array(moments)
    moments = np.sum(moments) * (conversion**2)
    return moments


#########################################################################################

def pega_dipole_ground(file):
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch = False
        for line in log_file:
            if 'Dipole Moment (Debye)' in line:
                catch = True
            elif catch:
                line = line.split()
                dipole = [float(line[1]),float(line[3]),float(line[5])]
                catch = False
                break    
    # Match the atomic units used by the excited-state dipoles.
    return np.array(dipole)[np.newaxis, :] / 2.541746

def pega_dipole_ground_singlet(file):
    dipole = np.zeros((1, 3))
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch_A, catch_B = False, False
        for line in log_file:
            if 'State A: ccsd: 0/A' in line:
                catch_A = True
            elif catch_A and "State B: eomee_ccsd/rhfref/singlets:" in line:   
                catch_B = True
            elif '-----------------------------------------------------' in line:
                catch_A, catch_B = False, False    
            elif catch_A and catch_B and 'A->B:' in line:
                line = line.split()
                dipole = np.vstack((dipole,[float(line[3].replace(',','')),float(line[5].replace(',','')),float(line[7].replace(')',''))]))
                catch_A, catch_B = False, False
    dipole = dipole[1:, :]
    return dipole

def pega_dipole_triplets(file, state):
    dipole = np.zeros((1, 3))
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch_A = False
        for line in log_file:
            if 'Solving for EOMEE-CCSD A triplet states.' in line:
                catch_A = True
            elif catch_A and "Dipole moment (a.u.)" in line:   
                line = line.split()
                dipole = np.vstack((dipole,[float(line[5].replace(',','')),float(line[7].replace(',','')),float(line[9].replace(')',''))]))
                
    dipole = dipole[1:, :]
    dipole = dipole[state, :]
    return np.array(dipole)[np.newaxis, :] 

def pega_dipole_triplet_triplet(file,state):
    dipole = np.zeros((1, 4))
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch = False
        states = []
        for line in log_file:
            if '----------------------------------------' in line:
                states = []
                catch = False
            if 'State A: eomee_ccsd/rhfref/triplets:' in line and len(states) == 0:
                line = line.split()
                state_num = int(line[-1].replace('/A',''))
                states.append(state_num)
            elif 'State B: eomee_ccsd/rhfref/triplets:' in line and len(states) == 1:
                line = line.split()
                state_num = int(line[-1].replace('/A',''))
                states.append(state_num)
                if state+1 in states:
                    catch = True    
            elif catch and "A->B:" in line:
                if states[0] == state+1:
                    x = states[1]
                else:
                    x = states[0]       
                line = line.split()
                dipole = np.vstack((dipole,[x,float(line[3].replace(',','')),float(line[5].replace(',','')),float(line[7].replace(')',''))]))
                catch = False
                states = []
    dipole = dipole[1:, :]
    #sort by first column
    dipole = dipole[dipole[:,0].argsort()]
    return dipole[:,1:]

def phosph_osc(file, n_state, singlets, triplets):
    total_moments = []
    ground_dipoles = pega_dipole_ground(file)
    ground_singlet_dipoles = pega_dipole_ground_singlet(file)  
    ground_dipoles = np.vstack((ground_dipoles, ground_singlet_dipoles))
    for n_triplet in range(n_state):
        triplet_dipoles = pega_dipole_triplets(file,n_triplet)
        triplet_triplet_dipoles = pega_dipole_triplet_triplet(file,n_triplet)
        triplet_dipoles = np.vstack((triplet_dipoles, triplet_triplet_dipoles))
        # Fixing the order
        order = np.arange(1, n_state)
        order = np.insert(order, n_triplet, 0)
        triplet_dipoles = triplet_dipoles[order, :]
        moments = moment(
            file,
            singlets,
            triplets,
            ground_dipoles,
            triplet_dipoles,
            n_triplet,
        )
        total_moments.append(moments)
    total_moments = np.array(total_moments)
    term = E_CHARGE * (HBAR_J**2) / triplets
    #print(total_moments.shape,term.shape)
    osc_strength = (2 * MASS_E) * total_moments / (3 * term)
    return osc_strength[np.newaxis, :]

##GETS TRANSITION DIPOLE MOMENTS#########################################################
def pega_oscs(files, initial, nstates=None):
    spin = initial[0].upper()
    source = int(initial[1:])
    label = {"S": "singlets", "T": "triplets"}[spin]
    rows = []
    for file in files:
        states = []
        strengths = {}
        with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
            for line in log_file:
                if "Have a nice day" in line:
                    break
                if "State A:" in line:
                    states = []
                    if f"eomee_ccsd/rhfref/{label}:" in line:
                        states.append(int(line.split()[-1].split("/")[0]))
                elif "State B:" in line:
                    if f"eomee_ccsd/rhfref/{label}:" in line:
                        states.append(int(line.split()[-1].split("/")[0]))
                elif "-----------------------" in line:
                    states = []
                elif len(states) == 2 and "Oscillator strength (a.u.):" in line:
                    if source in states:
                        target = states[1] if states[0] == source else states[0]
                        strengths[target] = float(line.split()[-1])
                    states = []
        if nstates is None:
            targets = sorted(t for t in strengths if t > source)
        else:
            if source < 1 or source > nstates:
                raise ValueError(f"{file}: {initial} is outside {nstates} retained states.")
            targets = range(source + 1, nstates + 1)
        missing = [t for t in targets if t not in strengths]
        if missing:
            raise ValueError(f"{file}: missing oscillator strengths from {initial} "
                             f"to {spin} roots {missing}.")
        rows.append([strengths[t] for t in targets])
    return np.array(rows, dtype=float)


#########################################################################################

##GETS SOCS BETWEEN S0 AND EACH TRIPLET SUBLEVEL#########################################
def soc_s0(file, mqn):
    if mqn == '-1':
        mqn = '(L-)'
    elif mqn == '0':
        mqn = '(L0)'
    else:
        mqn = '(L+)'        
    socs = np.zeros((1))
    #n_state += 1  # order_t[n_state] + 1
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch_A, catch_B = False, False
        for line in log_file:
            if "State A: ccsd: 0/A" in line:
                catch_A = True
                catch_B = False
            elif catch_A and "State B: eomee_ccsd/rhfref/triplets:" in line:# and f'{n_state}/A' in line:                    
                catch_B = True
            elif "--------------------------------------" in line:
                catch_A, catch_B = False, False
            #elif catch_A and "State B: eomee_ccsd/rhfref/triplets:" in line and f'{n_state}/A' not in line:                    
            #    catch_A = False
            elif catch_A and catch_B and 'Hso'+mqn in line:
                line = line.split()
                number = line[-1].replace('(','').replace(')','')
                real_part = float(number.split(',')[0])
                img_part = float(number.split(',')[1])
                complex_soc = real_part + img_part * 1j
                complex_soc = complex_soc.conjugate()
                socs = np.vstack((socs, np.array([complex_soc])))
                catch_A, catch_B = False, False
    socs = socs[1:, :]
    return socs * 0.12398 / 1000


#########################################################################################


##GETS SOCS BETWEEN Sm AND EACH Tn SUBLEVEL##############################################
def soc_t1(file, mqn, n_state):
    if mqn == '-1':
        mqn = '(L-)'
    elif mqn == '0':
        mqn = '(L0)'
    else:
        mqn = '(L+)' 
    socs = np.zeros((1))
    n_state += 1
    with open("Geometries/" + file, "r", encoding="utf-8") as log_file:
        catch_A, catch_B = False, False
        for line in log_file:
            if "State B: eomee_ccsd/rhfref/triplets:" in line and line.split()[-1] == f'{n_state}/A':
                catch_A = True
            elif "State A: eomee_ccsd/rhfref/singlets:" in line:                    
                catch_B = True
                catch_A = False
            elif "--------------------------------------" in line:
                catch_A, catch_B = False, False    
            elif catch_A and catch_B and 'Hso'+mqn in line:
                line = line.split()
                number = line[-1].replace('(','').replace(')','')
                real_part = float(number.split(',')[0])
                img_part = float(number.split(',')[1])
                complex_soc = real_part + img_part * 1j
                complex_soc = complex_soc.conjugate()
                socs = np.vstack((socs, np.array([complex_soc])))
                catch_A, catch_B = False, False
    socs = socs[1:, :]
    return socs * 0.12398 / 1000

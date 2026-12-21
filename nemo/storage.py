"""Portable LX: plain CSV, or HDF5 with numeric FC arrays and no Python objects."""
import io
import os
import numpy as np
import pandas as pd

MAGIC = b"\x89HDF\r\n\x1a\n"


def write_fc(path, frame, pairs):
    import h5py
    with h5py.File(path, "x") as f:
        f.attrs["nemo_fc_version"] = 1
        scalars = f.create_group("scalars")
        scalars.attrs["initial"] = str(frame.ensemble.iloc[0])
        scalars.attrs["kbT"] = float(frame.kbT.iloc[0])
        # Preserve column order, including all higher roots.
        f.create_dataset("ensemble", data=np.bytes_(frame.to_csv(index=False).encode()))
        fc = f.create_group("fc")
        for target, pair in pairs.items():
            group = fc.create_group(target)
            for key, value in pair.items():
                if isinstance(value, np.ndarray):
                    group.create_dataset(key, data=value, compression="gzip", shuffle=True)
                else:
                    group.attrs[key] = value


def read_lx(file):
    if isinstance(file, (str, os.PathLike)):
        with open(file, "rb") as stream:
            header = stream.read(8)
    else:
        pos = file.tell()
        header = file.read(8)
        file.seek(pos)
    if header != MAGIC:
        return pd.read_csv(file)
    import h5py
    with h5py.File(file, "r") as f:
        if f.attrs.get("nemo_fc_version") != 1:
            if "scalars" in f and "ensemble" in f and "axis0" in f["scalars"]:
                return _two_ic(f)
            raise ValueError("Unsupported HDF5 LX schema. Expected NEMO FC version 1")
        frame = pd.read_csv(io.BytesIO(f["ensemble"][()]), float_precision="round_trip")
        if len(frame) != 1 or frame.ensemble[0] != f["scalars"].attrs["initial"]:
            raise ValueError("Invalid FC ensemble")
        pairs = {}
        for target, group in f["fc"].items():
            pair = dict(group.attrs)
            for key in group:
                pair[key] = group[key][:]
            if not np.isclose(pair["corr"][0], 1) or pair["dt"] <= 0 or pair["width"] <= 0:
                raise ValueError("Invalid FC grid or normalization")
            pairs[target] = pair
        frame.attrs["fc"] = pairs
        return frame


def _two_ic(f):
    """Import the electronic portion of the old pandas fixed-format two_ic LX."""
    import pickletools
    import re
    import warnings

    states = set()

    def numeric(group):
        columns = {}
        for key in group:
            if not re.fullmatch(r'block\d+_items', key):
                continue
            names = group[key][:].astype(str)
            values = group[key.replace('_items', '_values')]
            if values.dtype.kind in "iuf":
                columns.update(zip(names, values[:].T))
            elif "initial" in names or "ensemble" in names:
                # Read only literal labels from the old pandas object column.
                # Never deserialize an uploaded Python pickle.
                for _, value, _ in pickletools.genops(values[0].tobytes()):
                    if isinstance(value, str) and re.fullmatch('[ST][0-9]+', value):
                        states.add(value)
        return pd.DataFrame(columns)

    data, scalars = numeric(f['ensemble']), numeric(f['scalars'])
    if len(states) != 1 or 'kbT' not in scalars or 'geometry' not in data:
        raise ValueError("Unrecognized two_ic ensemble")
    data['ensemble'] = states.pop()
    data['kbT'] = scalars.kbT.iloc[0]
    directions = {}
    for key in data.columns:
        if re.fullmatch(r'r_[st]\d+', key):
            state = key[2:]
            theta, phi = data['theta_'+state], data['phi_'+state]
            for axis, component in zip("xyz", (np.sin(theta)*np.cos(phi),
                                              np.sin(theta)*np.sin(phi), np.cos(theta))):
                directions[f'dmu_{state}_{axis}'] = data[key]*component
    warnings.warn("Loaded two_ic electronic ensemble only. Legacy derivative-coupling "
                  "tables are not FC correlations and will not produce an IC rate.")
    return pd.concat([data, pd.DataFrame(directions, index=data.index)], axis=1)

import io
import numpy as np
import matplotlib.pyplot as plt
import scipy.io
import pandas as pd
from glob import glob
import datetime
import time
import re
import h5py
import os
import sys

dataset_path = "/home/data/NDClab/analyses/thrive-theta-ddm/"

arr_path = f"{dataset_path}/derivatives/preprocessed/TF_arrays/resting_state/"
helper_data = h5py.File(
    glob(f"{dataset_path}/derivatives/preprocessed/TF_outputs/stim_resting_state/resp/seed_1/wPLI/sub-*.mat")[0]
)
nbchan = 32
freqs = helper_data['frequency'][:].ravel()
freq_bin = freqs[1] - freqs[0]

ch_locs = [str(i) for i in range(1, nbchan+1)]

stim_data = pd.DataFrame({"sub" : [410009, 410018], "peak": [3.5, 4.0]})
m = "wPLI_pooled_middle1500ms_condition"
conditions = [
    "111",
    "222",
    "333",
    "444",
]

chs_to_connect = ['18', '19']

for c in conditions:
    tf_arr = scipy.io.loadmat(f"{arr_path}/{m}_{c}.mat")
    tf_data = tf_arr[f"{m}_{c}"]       
    assert tf_data.shape[1:] == (nbchan, len(freqs)), f"Check your {m.split('_')[0]} data!"
    sub_ids = tf_arr['subjects']
    pattern = r'sub-(\d+)'
    sub_ids = [int(re.search(pattern, i).group(1)) for i in sub_ids]
    assert len(sub_ids) == tf_data.shape[0]
    for band in [
        "4_to_7",
        "4_to_8",
        "peak",
        "one_above_peak",
        "one_below_peak",
                ]:

        ch = chs_to_connect
        ch_idx = []
        for channel in ch:
            if channel in ch_locs:
                ch_idx.append(ch_locs.index(channel))

        assert len(ch_idx) == len(ch), f"Missing channels: {set(ch) - set(ch_locs)}"
        tf_df = pd.DataFrame(columns = ["sub", f"{m.split('_')[0]}_{c}_{band}"])
        
        for sub_id in range(tf_data.shape[0]):
            subject_peak_freq = stim_data.loc[stim_data["sub"] == sub_ids[sub_id], "peak"].item()
            if band == "4_to_7":
                fmin = 4
                fmax = 7
            elif band == "4_to_8":
                fmin = 4
                fmax = 8
            elif band == "peak":
                fmin = subject_peak_freq
                fmax = subject_peak_freq
            elif band == "one_above_peak":
                fmin = subject_peak_freq + freq_bin
                fmax = subject_peak_freq + freq_bin
            elif band == "one_below_peak":
                fmin = subject_peak_freq - freq_bin
                fmax = subject_peak_freq - freq_bin
            else: raise ValueError(f"Unknown band: {band}")
            # print(f"{band} for sub-{sub_ids[sub_id]} is [{fmin} to {fmax} Hz]")
            
            fmin_idx = np.argmin(np.abs(freqs-fmin))
            assert freqs[fmin_idx] == fmin, "Check your freqs!"
            fmax_idx = np.argmin(np.abs(freqs-fmax))
            assert freqs[fmax_idx] == fmax, "Check your freqs!"
            
            sub_avg = tf_data[sub_id, :, :]
            assert sub_avg.shape == (nbchan, len(freqs)), f"Check your {m.split('_')[0]} data!"
            
            ch_avg = np.mean(sub_avg[ch_idx, :], 0)
            assert len(ch_avg)== len(freqs), f"Check your {m.split('_')[0]} data!"
            
            freq_avg = np.mean(ch_avg[fmin_idx:fmax_idx+1], 0)
        
            tf_df.loc[sub_id, "sub"] = sub_ids[sub_id]
            tf_df.loc[sub_id, f"{m.split('_')[0]}_{c}_{band}"] = freq_avg
        
        stim_data = stim_data.merge(tf_df, on="sub", how="left")

stim_data.to_csv(f"{dataset_path}/derivatives/csv/stim_data/stim_wpli_{datetime.datetime.now()}.csv", index=False)
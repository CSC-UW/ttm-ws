"""Quality metrics and flags of the given units in a run's analyzer. args: run_dir unit_id ..."""
import sys, spikeinterface.full as si
az = si.load_sorting_analyzer(f"{sys.argv[1]}/analyzer.zarr", load_extensions=False)
qm = az.get_extension("quality_metrics").get_data()
ids, keys = list(az.unit_ids), [k for k in az.sorting.get_property_keys() if k != "group"]
for u in map(int, sys.argv[2:]):
    i = ids.index(u)
    print(f"{u} TT{int(az.sorting.get_property('group')[i]) + 1}:",
          f"num_spikes {int(qm.loc[u, 'num_spikes'])},",
          ", ".join(f"{c} {qm.loc[u, c]:.3g}" for c in ("firing_rate", "snr", "isi_violations_ratio", "presence_ratio")),
          "|", ", ".join(f"{k} {az.sorting.get_property(k)[i]}" for k in keys))

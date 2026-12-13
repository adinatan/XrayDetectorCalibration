"""Export LCLS-I xpptut15 run 610 to MATLAB for the SF6 student exercise."""
import argparse
import os
import tempfile
import numpy as np
from scipy.io import savemat

SOURCE = "exp=xpptut15:run=610"
SHAPE = (8, 512, 1024)


def native(array, label):
    if array is None or np.shape(array) != SHAPE:
        raise ValueError("{} requires {}, got {}. Check run calibration and alias.".format(
            label, SHAPE, np.shape(array)))
    return np.asarray(array)


def export(events, detector, ebeam, count, energy_ev=None):
    """Simple mean for practice. Each retained shot contributes equally."""
    total = np.zeros(SHAPE, dtype=np.float64)
    energies = []
    selected = []
    for index, evt in enumerate(events):
        energy = energy_ev
        if energy is None:
            beam = ebeam.get(evt)
            if beam is None or not hasattr(beam, "ebeamPhotonEnergy"):
                continue
            energy = beam.ebeamPhotonEnergy()
        if energy is None or not np.isfinite(energy) or not 1000 < energy < 100000:
            continue
        frame = detector.calib(evt)
        if frame is None:
            continue
        frame = native(frame, "calib")
        if not energies:
            coords = detector.coords_xyz(evt)
            if coords is None or len(coords) != 3:
                raise ValueError("Missing geometry constants for run 610.")
            maps = {key: native(value, key).astype(np.float64).transpose(2, 1, 0)
                    for key, value in zip(("xJF", "yJF", "zJF"), coords)}
            status = native(detector.mask(evt, status=True), "status mask")
            good = np.isfinite(status) & (status > 0)
        finite = np.isfinite(frame)
        good &= finite
        total[finite] += frame[finite]
        energies.append(energy)
        selected.append(index)
        if len(energies) == count:
            break
    if not energies:
        raise RuntimeError("No usable frames. Check EBeam, detector and calibration. "
                           "For unavailable EBeam use --energy-ev with a verified value.")
    if not good.any():
        raise RuntimeError("No valid pixels across the selected frames.")
    maps.update(imJF=(total / len(energies)).astype(np.float32).transpose(2, 1, 0),
                mask0=good.transpose(2, 1, 0), photon_energy=np.asarray(energies),
                source_run=SOURCE, event_index_zero_based=np.asarray(selected),
                energy_source="EBeam" if energy_ev is None else "user supplied",
                normalization="equal shot mean, no incident intensity correction")
    return maps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--shots", type=int, default=200)
    parser.add_argument("--energy-ev", type=float, help="Override EBeam with verified eV")
    parser.add_argument("--output", default="sf6_run610.mat")
    args = parser.parse_args()
    if args.shots < 1 or os.path.exists(args.output):
        parser.error("Choose a positive shot count and a new output filename.")
    import psana
    ds = psana.DataSource(SOURCE)
    detector = psana.Detector("jungfrau4M")
    beam = psana.Detector("EBeam") if args.energy_ev is None else None
    data = export(ds.events(), detector, beam, args.shots, args.energy_ev)
    folder = os.path.dirname(os.path.abspath(args.output))
    with tempfile.NamedTemporaryFile(dir=folder, suffix=".mat", delete=False) as tmp:
        path = tmp.name
    try:
        savemat(path, data, do_compression=True)
        os.link(path, args.output)
    finally:
        os.remove(path)
    print("Saved {} frames, median {:.2f} eV, {:.1f}% usable pixels to {}".format(
        len(data["photon_energy"]), np.median(data["photon_energy"]),
        100 * np.mean(data["mask0"]), args.output))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2024 Shujie Li

import os
import warnings
from pathlib import Path
import argparse

from acts.examples import (
    GaussianVertexGenerator,
    ParametricParticleGenerator,
    FixedMultiplicityGenerator,
    EventGenerator,
    RandomNumbers,
)

import acts.examples.dd4hep
import acts.examples.geant4

import epic
from material_recording import runMaterialRecording

_material_recording_executed = False


def main():

    p = argparse.ArgumentParser()
    p.add_argument(
        "-n", "--events", type=int, default=1000, help="Number of events to generate"
    )
    p.add_argument(
        "--skip", type=int, default=0, help="Number of events to skip (to split a scan over several processes)"
    )
    p.add_argument(
        "-t", "--tracks", type=int, default=100, help="Particle tracks per event"
    )
    p.add_argument(
        "-i", "--xmlFile", type=str, default=os.environ.get("DETECTOR_PATH", "") + os.environ.get("DETECTOR_CONFIG", "") + ".xml", help="DD4hep input file"
    )
    p.add_argument(
        "-o", "--outputName", type=str, default="geant4_material_tracks.root", help="Name of the output rootfile"
    )
    p.add_argument(
        "--eta_min",
        type=float,
        default=-8.0,
        help="eta min (optional)",
    )
    p.add_argument(
        "--eta_max",
        type=float,
        default=8.0,
        help="eta max (optional)",
    )
    args = p.parse_args()

    detector = epic.getDetector(
        args.xmlFile)

    runMaterialRecording(
        detector=detector,
        s=acts.examples.Sequencer(events=args.events, skip=args.skip, numThreads=1),
        tracksPerEvent=args.tracks,
        etaRange=(args.eta_min, args.eta_max),
        outputFileBase=os.path.join(os.getcwd(), args.outputName.replace(".root", "")),
    ).run()


if "__main__" == __name__:
    main()

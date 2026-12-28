#!/usr/bin/env python3
# SPDX-License-Identifier: LGPL-3.0-or-later
# Copyright (C) 2024 Shujie Li

import os
import argparse

import acts
from acts.json import MaterialMapJsonConverter
from acts.examples.json import JsonMaterialWriter, JsonFormat

import epic

if "__main__" == __name__:
    p = argparse.ArgumentParser(
        description="Script to generate geometry-map.json for ePIC geometry"
    )
    p.add_argument(
        "-i",
        "--xmlFile",
        default=(
            os.environ.get("DETECTOR_PATH", "")
            + "/"
            + os.environ.get("DETECTOR_CONFIG", "")
            + ".xml"
        ),
        help="Input xml file containing ePIC geometry",
    )
    p.add_argument(
        "-o",
        "--outputName",
        type=str,
        default="geometry-map",
        help="output name for the geometry JSON file (without .json extension)",
    )
    args = p.parse_args()

    detector = epic.getDetector(args.xmlFile)
    trackingGeometry = detector.trackingGeometry()

    # Acts v48 geometry.py writes the versioned material document, which has no
    # surface bounds. writeMapConfig.py, configureMap.py and the Mat_map*.C
    # macros still read the legacy layout, so write that directly.
    jmConverterCfg = MaterialMapJsonConverter.Config(
        processSensitives=True,
        processApproaches=True,
        processRepresenting=True,
        processBoundaries=True,
        processVolumes=True,
        processNonMaterial=True,
        context=acts.GeometryContext.dangerouslyDefaultConstruct(),
    )
    JsonMaterialWriter(
        level=acts.logging.WARNING,
        converterCfg=jmConverterCfg,
        fileName=args.outputName,
        writeFormat=JsonFormat.Json,
    ).write(trackingGeometry)

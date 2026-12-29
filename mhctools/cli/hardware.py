# Copyright (c) 2026 Mount Sinai School of Medicine
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0

"""CLI for inspecting local hardware detected by mhctools."""

from __future__ import annotations

import json
import os
import sys

from ..hardware import GIB, detect_hardware
from .errors import CLI_ERROR_TYPES, cli_error_message
from .formatting import format_table
from .help import HelpArgumentParser as ArgumentParser


def _format_bytes(num_bytes: int | None) -> str:
    if num_bytes is None:
        return "unknown"
    return f"{num_bytes / GIB:.1f} GiB"


def make_parser(command_name: str = "hardware"):
    """Build the parser for ``mhctools hardware`` without probing devices."""
    parser = ArgumentParser(
        prog=f"mhctools {command_name}",
        description=(
            "Report detected CPUs, host RAM, CUDA GPUs, Apple Silicon MPS, "
            "Docker availability, and active MHCTOOLS_* hardware overrides."
        ),
    )
    parser.add_argument(
        "--json", action="store_true",
        help="Emit machine-readable JSON",
    )
    parser.add_argument(
        "--refresh", action="store_true",
        help="Re-probe hardware instead of using the process cache",
    )
    parser.add_argument(
        "--no-docker", action="store_true",
        help="Skip probing Docker daemon availability",
    )
    parser.add_argument(
        "--no-torch", action="store_true",
        help="Skip importing PyTorch for CUDA/MPS checks",
    )
    return parser


def _print_human(profile) -> None:
    rows = [
        ("Platform", profile.platform or "unknown"),
        ("CPUs (effective)", str(profile.cpu_count)),
        ("Host RAM", _format_bytes(profile.host_ram_bytes)),
        ("CUDA GPUs", str(len(profile.cuda_devices))),
        ("Apple Silicon MPS", "yes" if profile.mps_available else "no"),
        ("Docker daemon", "yes" if profile.docker_available else "no"),
    ]
    print(format_table(("RESOURCE", "VALUE"), rows, stream=sys.stdout))

    if profile.cuda_devices:
        print()
        gpu_rows = [
            (
                gpu.device_str,
                gpu.name,
                _format_bytes(gpu.free_vram_bytes),
                _format_bytes(gpu.total_vram_bytes),
            )
            for gpu in profile.cuda_devices
        ]
        print(
            format_table(
                ("DEVICE", "GPU", "FREE VRAM", "TOTAL VRAM"),
                gpu_rows,
                stream=sys.stdout,
            )
        )

    overrides = {
        key: os.environ[key]
        for key in (
            "CUDA_VISIBLE_DEVICES",
            "MHCTOOLS_DEVICE",
            "MHCTOOLS_NUM_WORKERS",
            "MHCTOOLS_PRECISION",
        )
        if key in os.environ
    }
    if overrides:
        print()
        override_rows = [(k, v if v != "" else '""') for k, v in overrides.items()]
        print(
            format_table(
                ("ENVIRONMENT OVERRIDE", "VALUE"),
                override_rows,
                stream=sys.stdout,
            )
        )


def main(args_list=None, command_name: str = "hardware") -> int:
    """Run ``mhctools hardware``."""
    parser = make_parser(command_name=command_name)
    args = parser.parse_args(args_list)
    try:
        profile = detect_hardware(
            refresh=args.refresh,
            probe_torch=not args.no_torch,
            probe_docker=not args.no_docker,
        )
    except CLI_ERROR_TYPES as error:
        parser.error(cli_error_message(error))

    if args.json:
        payload = profile.to_dict()
        payload["mhctools_device"] = os.environ.get("MHCTOOLS_DEVICE")
        payload["mhctools_num_workers"] = os.environ.get("MHCTOOLS_NUM_WORKERS")
        payload["mhctools_precision"] = os.environ.get("MHCTOOLS_PRECISION")
        print(json.dumps(payload, indent=2))
    else:
        _print_human(profile)
    return 0

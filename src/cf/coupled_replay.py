"""Replay crystal trajectories with coupled J=0 and J=2 nuclear responses."""

import argparse
import json

from . import tensor_replay


def rerun(source, outer, scattering, out, jobs=1, *, refine=False, verify=False):
    """Use the two spin sectors from the same archive for each nuclear variation."""
    return tensor_replay.rerun(
        source, outer, scattering, out, jobs, singlet=None, refine=refine, verify=verify
    )


def add_arguments(parser):
    tensor_replay.add_arguments(parser, paired=True)


def execute(args):
    return rerun(
        args.source,
        args.outer,
        args.scattering,
        args.out,
        args.jobs,
        refine=args.refine,
        verify=args.verify,
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    print(json.dumps(execute(parser.parse_args(argv)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

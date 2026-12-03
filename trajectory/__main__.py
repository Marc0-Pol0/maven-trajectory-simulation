"""Command-line entry point: python -m trajectory <experiment> [--out DIR] [--no-show]"""

import argparse
from pathlib import Path

import matplotlib

from . import hohmann, maven

EXPERIMENTS = {
    'hohmann-transfer': (hohmann.transfer_burns, 'Two-body transfer with a weak, exact and strong burn'),
    'hohmann-dv': (hohmann.dv_sweep, 'Simulated vs analytic delta-v'),
    'maven-hohmann': (maven.launch_at_hohmann_speed, 'MAVEN launched at the one-body Hohmann speed'),
    'maven-max': (lambda: maven.launch_at_hohmann_speed(with_max=True), 'Same, plus a launch 1.75x faster'),
    'maven-speed-scan': (maven.speed_scan, 'MAVEN for launch speeds from 32,560 m/s upwards'),
    'maven-position-scan': (maven.position_scan, 'MAVEN for starting points 1-2 Earth radii ahead of Earth'),
    'maven-speed-window': (maven.speed_window, 'MAVEN for launch speeds between 54,300 and 54,900 m/s'),
    'maven-bisection': (maven.bisection, 'Bisection on the launch speed to reach Mars'),
}


def main():
    parser = argparse.ArgumentParser(
        prog='python -m trajectory',
        description='Run an experiment and save its figure.',
        epilog='\n'.join(f'  {name:20} {doc}' for name, (_, doc) in EXPERIMENTS.items()),
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('experiment', choices=[*EXPERIMENTS, 'all'], metavar='experiment',
                        help='one of the experiments below, or "all"')
    parser.add_argument('--out', type=Path, default=Path('docs/figures'), help='output directory (default: docs/figures)')
    parser.add_argument('--no-show', action='store_true', help="save the figure without opening a window")
    args = parser.parse_args()

    if args.no_show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    args.out.mkdir(parents=True, exist_ok=True)
    names = list(EXPERIMENTS) if args.experiment == 'all' else [args.experiment]
    for name in names:
        print(f'Running {name}...', flush=True)
        result = EXPERIMENTS[name][0]()
        if name == 'maven-bisection':
            result, theory, found = result
            print(f'  one-body Hohmann launch speed: {theory:,.0f} m/s')
            print(f'  launch speed found by bisection: {found:,.0f} m/s ({found / theory:.2f}x)')
        path = args.out / f"{name.replace('-', '_')}.png"
        result.savefig(path, dpi=150, bbox_inches='tight')
        print(f'  saved {path}')
    if not args.no_show:
        plt.show()


if __name__ == '__main__':
    main()

"""
Prints the version, and optionally the dependencies and the software environment
"""
from pypeit.scripts import scriptbase


class Version(scriptbase.ScriptBase):

    @classmethod
    def get_parser(cls, width=None):
        """
        Construct the command-line argument parser, with the options to print the
        dependencies and write the environment file.
        """
        parser = super().get_parser(
            description='Print the version of PypeIt, and optionally its dependencies or '
                        'the full software environment.', width=width
        )
        parser.add_argument(
            '--dependencies', default=False, action='store_true',
            help='Also print the Python version, the platform, and the installed version of '
                 'each dependency PypeIt declares.'
        )
        parser.add_argument(
            '--environment', type=str, default=None,
            help='Write the full software environment (every installed package, with its '
                 'version) to this JSON file, e.g. to attach to a bug report.'
        )
        return parser

    @classmethod
    def main(cls, args):
        import json
        import pypeit
        from pypeit.pkg import environment

        print('The version of PypeIt is: {:s}'.format(pypeit.__version__))
        if args.dependencies:
            print(json.dumps(environment.explicit_dependencies(), indent=2))
        if args.environment is not None:
            environment.write_environment_file(args.environment)
            print(f'Wrote the software environment to {args.environment}')

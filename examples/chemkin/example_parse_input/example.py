from pathlib import Path

from ccstoolkit.chemkin import parse_input

path = Path(__file__).parent.parent / "input_file.txt"
input_ = parse_input(path)

print(input_,'\n')
print(input_.scheme,'\n')
print(input_.reactor,'\n')
[print(run,'\n') for run in input_.reactor.runs.values()]

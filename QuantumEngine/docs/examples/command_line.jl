# # The command line
#
# The program `quantum_engine` runs an input file: `quantum_engine run water.inp`. This
# example calls the function behind it, `QuantumEngine.CLI.run_command`, which returns the exit
# code. The command prints the log to the terminal and writes it to `water.log` beside the
# input file; the script shows the file.

using QuantumEngine

dir = mktempdir()
path = joinpath(dir, "water.inp")
write(
    path, """
    method rhf
    basis sto-3g
    geometry angstrom
    O  0.000  0.000  0.117
    H  0.000  0.757 -0.469
    H  0.000 -0.757 -0.469
    end
    """
);

code = QuantumEngine.CLI.run_command(["run", path])
println("exit code: ", code)
print(read(joinpath(dir, "water.log"), String))

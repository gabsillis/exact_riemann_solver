import numpy as np
import subprocess
import matplotlib.pyplot as plt

nsamples = 1000
x = np.linspace(0, 1, nsamples)

uLstring = "1.0 0.0 1.0"
uRstring = "0.125 0.0 0.1"
xstring = " ".join(map(str, x))
input = uLstring + " " + uRstring + " " + xstring

# call the Riemann solver
proc = subprocess.run(["./build/src/riemann_app", "-t=0.2"],
                      input=input, text=True, capture_output=True)
output = proc.stdout

# Load the output directly into a NumPy array
data = np.loadtxt(output.splitlines())

fix, ax = plt.subplots()

ax.plot(x, data[:, 0])
ax.grid()

plt.show()

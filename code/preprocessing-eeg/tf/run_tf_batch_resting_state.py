import subprocess
import sys
import time

#session = sys.argv[1]

# Define your parameter space
conditions = [
'111',
'222',
'333',
'444',
]

for cond in conditions:
    # Construct the sbatch command with --export
    # ALL inherits the default environment, then we add our custom vars
    cmd = [
	"sbatch",
	f"--export=ALL,COND={cond}",
	"run_tf_P_resting_state.sub"
    ]
    
    # Execute the command
    result = subprocess.run(cmd, check=True, capture_output=True, text=True)
    
    if result.returncode == 0:
        print(f"Submitted: Condition {cond} -> {result.stdout.strip()}")
    else:
        print(f"Error submitting {sess}: {result.stderr}")
    time.sleep(4)

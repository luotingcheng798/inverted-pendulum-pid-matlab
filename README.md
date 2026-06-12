# Inverted Pendulum PID Control in MATLAB

MATLAB simulation project for first-order inverted pendulum balance control with classical PID and EBBO-optimized PID parameters.

## What It Does

- builds a simplified inverted-pendulum closed-loop simulation
- compares baseline PID controllers with EBBO-optimized PID settings
- evaluates response quality with overshoot, settling behavior, steady-state error, and integral error metrics
- exports comparison plots and a controller metric table

## Project Structure

```text
compare_controllers_main.m       main comparison experiment
controller_design.m              controller parameter definitions
simulate_closed_loop.m           closed-loop simulation helper
cost_eval_controller.m           controller objective function
EBBO.m                           optimizer implementation
controller_comparison_results.csv
figures/                         generated comparison plots
demo/                            poster image and short metric summary
```

## Run

Open MATLAB in this folder and run:

```matlab
compare_controllers_main
```

## Privacy Boundary

This public package contains only MATLAB source, generated figures, and summary metrics. It excludes personal documents, student identifiers, slide decks, CAD assemblies, and local report packages.

<div align="center">

# CENTRIFUGAL BLOWER DESIGN

</div>

## 01 / OVERVIEW

This repository contains a C++ program that performs the complete design calculation for a centrifugal blower, also called a centrifugal fan.

It is not a CAD model. It is not a simulation with a GUI. It is the logic. The math that comes before the drawing.

You provide the duty point and a few empirical coefficients. The program walks through the same procedure used in turbomachinery design textbooks, step by step, and outputs the geometry needed to build the blower.

This is a working prototype published as open source so anybody can improve it, correct it, extend it, and use it for learning or for real builds.

## 02 / WHAT IT CALCULATES

The program is divided into 3 main stages:

### Stage 1: Duty Point And Power
Input specifications:
    Delta_p = 140 mmwc
    Q = 1.61 m3/sec
    n = 2880 rpm

From these, the program calculates:
    Had = Adiabatic Head
    sigma = Speed Coefficient
    Ov_Eff = Overall Efficiency
    N_o = Output Power in kW
    N_i = Input Power in kW
    N_imax = Maximum Input Power in kW
    Qth = Theoretical Flow Rate

### Stage 2: Impeller Design
This is the core of the program.

Inlet Parameters:
    C0 = Suction velocity
    D0 = Eye diameter
    D1 = Inlet diameter
    u1 = Inlet peripheral velocity
    Cm0, Cm1, Cm1f = Meridional velocities
    Beta1f = Final inlet vane angle
    B1 = Inlet width
    B11 = Alternate inlet width check

Outlet Parameters:
    Cm2 = Outlet meridional velocity
    Beta2 = Outlet vane angle
    u2 = Outlet peripheral velocity
    D2, D21, D22, D23 = Outlet diameter through successive approximations
    B2 = Outlet width
    Z = Number of vanes
    Zcal = Calculated number of vanes for verification

The program uses iterative approximation, 3 passes for the inlet and 3 passes for the outlet. Each pass corrects for blade blockage and slip factor p, until the diameter converges.

Vane Development:
    Single curvature vane layout
    Input: radius points r, typically 7 to 10 values
    Output per radius: Sdr, Cm, w, Beta, B
    Output: G = 1 / (r * tan Beta)
    Output: Sd0 = Integrated wrap angle

This table is what you use to draw the vane profile.

### Stage 3: Volute Design
Method: Circular cross section, constant velocity.

Calculated:
    Cu3 = Tangential velocity at volute
    alpha3 = Flow angle at volute inlet
    C3 = Absolute velocity
    B3 = Volute width
    R3 = Volute base radius

Then for theta = 0, 45, 90, 135, 180, 225, 270, 315, 360 degrees, the program calculates:
    Q(theta) = Flow at that angle
    A(theta) = Area at that angle
    h(theta) = Height at that angle
    h(eff) = Effective height with clearance factor

This table is what you use to draw the volute spiral.

## 03 / ARCHITECTURE

    ┌─────────────────────────────────────────┐
    │              MAIN                       │
    │  Specs | Efficiencies | Power           │
    └──────────────────┬──────────────────────┘
                       │
    ┌──────────────────▼──────────────────────┐
    │           INLET DESIGN                  │
    │  3 Approximations For Beta1f            │
    └──────────────────┬──────────────────────┘
                       │
    ┌──────────────────▼──────────────────────┐
    │           OUTLET DESIGN                 │
    │  3 Approximations For D23               │
    └──────────────────┬──────────────────────┘
                       │
    ┌──────────────────▼──────────────────────┐
    │         IMPELLER()                      │
    │  Vane Development | Wrap Angle          │
    └──────────────────┬──────────────────────┘
                       │
    ┌──────────────────▼──────────────────────┐
    │          VOLUTE()                       │
    │  Spiral Growth | Area Table             │
    └─────────────────────────────────────────┘

Functions:
    main() = Controls the full design flow
    impeller() = Vane development calculation
    volute() = Volute casing calculation
    head_impeller() = Table header for impeller
    head_impl() = Table header for wrap angle
    head_volute() = Table header for volute
    print_heading() = Generic header helper

## 04 / HOW TO RUN

Requirements:
    A C++ compiler, g++ or MinGW on Windows
    Terminal or command prompt

Compile:

    g++ -o blower main.cpp

Run:

    ./blower

On Windows:

    blower.exe

The program is interactive. It will prompt for values in order. Example prompts:
    Enter the value of Me_Eff (0.92 to 0.98)
    Enter the value of Hy_Eff (0.76 to 0.86)
    Enter the value of Vo_Eff (0.95 to 0.98)
    Enter the value of hub diameter dh in m
    Enter the value of Km0 (0.9 to 1.0)
    Enter the value of A in m (0.000 to 0.002)
    Enter the value of Km1 (1.0 to 1.5)
    Enter the value of dlt in m
    Enter the value of Z
    Enter the value of DeltaBeta in degrees
    Enter the value of Mu (0.76 to 0.97)

And later for outlet, impeller radius points, and volute factor p.

Note: This version uses conio.h and getch() for pausing between tables. That works best on Windows. On Linux or Mac, you may need to remove getch() calls or replace them.

## 05 / INPUT GUIDE

These are typical ranges used in the program:

    Me_Eff = 0.92 to 0.98, Mechanical Efficiency
    Hy_Eff = 0.76 to 0.86, Hydraulic Efficiency
    Vo_Eff = 0.95 to 0.98, Volumetric Efficiency
    Km0 = 0.9 to 1.0, Cm0 / C0 ratio
    Km1 = 1.0 to 1.5, Cm1 / Cm0 ratio
    X = 0.8 to 0.9, Cm2 / Cm1 ratio
    w = 1.25 to 1.4, w1 / w2 ratio
    C = 0.5 to 0.8, Cu2 / u2 ratio
    Y = 0.5 to 0.65, Slip factor coefficient
    Mu = 0.76 to 0.97, Inlet correction factor
    p = 1.03 to 1.05, Volute radius factor

If you enter values outside these ranges, the math will still run, but the result may not be physically realistic.

## 06 / PROTOTYPE STATUS

This is version 0.1.0, a working prototype of the design logic.

It is intentionally published early so students, engineers, and makers can test it, find edge cases, improve the approximations, and add features like:
    File output to CSV
    Non interactive mode with config file
    Cross platform input without conio.h
    Support for backward, forward, and radial vanes
    Plotting of vane and volute profiles
    Unit selection, SI and Imperial

Core logic is complete. Polish and portability will evolve through open contributions.

## 07 / PHILOSOPHY

> Good hardware starts with good math.

Before you cut metal or print a part, the numbers must close. This program keeps that math transparent, step by step, so you can check every intermediate value instead of trusting a black box.

## 08 / CONTRIBUTE

This project is open to everybody. If you can improve the calculation, fix a portability issue, add validation, improve the output formatting, or add documentation, you are welcome to contribute. Fork the repository, create a branch, make your improvement, and open a pull request. Issues, ideas, and test cases are also welcome.

---

<div align="center">

**CENTRIFUGAL BLOWER DESIGN**
**From Duty Point To Geometry.**
`v0.1.0 Prototype | C++ | Open Source | Engineering Calculation`

</div>

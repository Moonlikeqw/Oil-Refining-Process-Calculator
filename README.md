Petroleum Processing Simulator (PPSim)

Full name in Russian
Engineering modeling system for the oil refining and stabilization process cycle

Brief description
PPSim is a comprehensive engineering program for modeling the complete oil processing process cycle, implemented in C++17. The program includes physically based models of all key stages of oil processing using equations of state, thermodynamic models, and chemical-physical calculations.

Key Features

Simulated Process Stages:
1. Mechanical Cleaning
- Gravity Settling Tank (Stokes' Law with Amendments)
- Hydrocyclone Separation (Plitt Model)
- Filtration (Kármán-Kozeny Equation)

2. Degassing
- Separation (Sud-Brown Model)
- Column Degassing (O'Connell Method)
- Vacuum Degassing (Henry Equation)

3. Dewatering
- Electrodehydrator (Taylor Model)
- Centrifugation
- Chemical Dewatering

4. Desalination
- Reverse Osmosis (Van't Hoff Model)
- Electrodialysis (Faraday Law)
- Ion Exchange

5. Thermal Stabilization
- Furnace Heating
- Distillation Column (Equation Peng-Robinson)
- Heat Exchangers (NTU Method)

Mathematical and Physical Models

Thermodynamics
- Peng-Robinson Equation of State
- Andrade-Walter Viscosity Model
- Density Calculation According to ASTM D1250
- Heat Capacity (Carr-Kobayashi-Burroughs Model)

Fluid Mechanics
- Stokes Law with Cunningham Correction
- Darcy-Weisbach Equation
- Colebrook-White Friction Model
- Reynolds, Prandtl, and Nusselt Numbers

Mass Transfer
- Henry's Law for Dissolved Gases
- Antoine Equation for Vapor Pressure
- Langmuir Model for Adsorption
- Stokes-Einstein Diffusion Equation

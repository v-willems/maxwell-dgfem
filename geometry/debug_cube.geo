SetFactory("OpenCASCADE");

// Simple rectangular waveguide for debugging
// Dimensions: 0.02m x 0.01m x 0.05m (length x width x height)
// This gives a/b = 2, good for TE10 mode

// Waveguide dimensions (very simple for initial debugging)
a = 0.01;  // width (y-direction)
b = 0.01;  // height (z-direction)
L = 0.05;  // SHORT length for fast debugging

// Create the rectangular waveguide
Box(1) = {0, 0, 0, L, a, b};

// Define physical surfaces
// Input port (x=0)
//Physical Surface("ABCI") = {1};
// Output port (x=L)
//Physical Surface("ABCO") = {2};

// Waveguide walls (Dirichlet boundary conditions)
Physical Surface("Dirichlet") = {1, 2, 3, 4, 5, 6};

// Physical volume
Physical Volume("Waveguide") = {1};

// Mesh settings for debugging (VERY coarse mesh)
Mesh.CharacteristicLengthMin = 0.01;  // 3mm minimum
Mesh.CharacteristicLengthMax = 0.03;  // 8mm maximum
Mesh.CharacteristicLengthFactor = 0.3; // Relatively coarse for debugging
Mesh.Algorithm3D = 4;                  // Frontal algorithm
Mesh.ElementOrder = 1;                 // Linear elements
Mesh.SaveAll = 1;

// Generate 3D mesh
Mesh 3;

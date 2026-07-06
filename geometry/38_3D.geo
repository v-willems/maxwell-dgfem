SetFactory("OpenCASCADE");

// First Plane
// Points
Point(1) = {0.0, 0.0, 0.0};
Point(2) = {0.1, 0, 0.0};
Point(3) = {0.1, 0.005, 0.0};
Point(4) = {0.1025, 0.005, 0.0};
Point(5) = {0.1025, 0, 0.0};
Point(6) = {0.1175, 0, 0.0};
Point(7) = {0.1175, 0.005, 0.0};
Point(8) = {0.12, 0.005, 0.0};
Point(9) = {0.12, 0, 0.0};
Point(10) = {0.2, 0, 0.0};
Point(11) = {0.2, 0.02, 0.0};
Point(12) = {0.12, 0.02, 0.0};
Point(13) = {0.12, 0.015, 0.0};
Point(14) = {0.1175, 0.015, 0.0};
Point(15) = {0.1175, 0.02, 0.0};
Point(16) = {0.1025, 0.02, 0.0};
Point(17) = {0.1025, 0.015, 0.0};
Point(18) = {0.1, 0.015, 0.0};
Point(19) = {0.1, 0.02, 0.0};
Point(20) = {0, 0.02, 0.0};

// Connecting Points by line
Line(1)  = {1, 2};
Line(2)  = {2, 3};
Line(3)  = {3, 4};
Line(4)  = {4, 5};
Line(5)  = {5, 6};
Line(6)  = {6, 7};
Line(7)  = {7, 8};
Line(8)  = {8, 9};
Line(9)  = {9, 10};
Line(10) = {10, 11};
Line(11) = {11, 12};
Line(12) = {12, 13};
Line(13) = {13, 14};
Line(14) = {14, 15};
Line(15) = {15, 16};
Line(16) = {16, 17};
Line(17) = {17, 18};
Line(18) = {18, 19};
Line(19) = {19, 20};
Line(20) = {20, 1};

// Creating the first plane surface
Line Loop(1) = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20};

Plane Surface(1) = {1};

// Second Plane
Point(21) = {0.0, 0.0, 0.005};
Point(22) = {0.1, 0, 0.005};
Point(23) = {0.1, 0.005, 0.005};
Point(24) = {0.1025, 0.005, 0.005};
Point(25) = {0.1025, 0, 0.005};
Point(26) = {0.1175, 0, 0.005};
Point(27) = {0.1175, 0.005, 0.005};
Point(28) = {0.12, 0.005, 0.005};
Point(29) = {0.12, 0, 0.005};
Point(30) = {0.2, 0, 0.005};
Point(31) = {0.2, 0.02, 0.005};
Point(32) = {0.12, 0.02, 0.005};
Point(33) = {0.12, 0.015, 0.005};
Point(34) = {0.1175, 0.015, 0.005};
Point(35) = {0.1175, 0.02, 0.005};
Point(36) = {0.1025, 0.02, 0.005};
Point(37) = {0.1025, 0.015, 0.005};
Point(38) = {0.1, 0.015, 0.005};
Point(39) = {0.1, 0.02, 0.005};
Point(40) = {0, 0.02, 0.005};


Line(21) = {21, 22};
Line(22) = {22, 23};
Line(23) = {23, 24};
Line(24) = {24, 25};
Line(25) = {25, 26};
Line(26) = {26, 27};
Line(27) = {27, 28};
Line(28) = {28, 29};
Line(29) = {29, 30};
Line(30) = {30, 31};
Line(31) = {31, 32};
Line(32) = {32, 33};
Line(33) = {33, 34};
Line(34) = {34, 35};
Line(35) = {35, 36};
Line(36) = {36, 37};
Line(37) = {37, 38};
Line(38) = {38, 39};
Line(39) = {39, 40};
Line(40) = {40, 21};

Line Loop(2) = {21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40};

Plane Surface(2) = {2};

// Joining both

Line(41) = {1, 21};
Line(42) = {2, 22};
Line(43) = {3, 23};
Line(44) = {4, 24};
Line(45) = {5, 25};
Line(46) = {6, 26};
Line(47) = {7, 27};
Line(48) = {8, 28};
Line(49) = {9, 29};
Line(50) = {10, 30};
Line(51) = {11, 31};
Line(52) = {12, 32};
Line(53) = {13, 33};
Line(54) = {14, 34};
Line(55) = {15, 35};
Line(56) = {16, 36};
Line(57) = {17, 37};
Line(58) = {18, 38};
Line(59) = {19, 39};
Line(60) = {20, 40};

// ABC Port 1

Line Loop(3) = {41, 40, 60, 20};

Plane Surface(3) = 3;

// ABC Port 2

Line Loop(4) = {50, 30, 51, 10};

Plane Surface(4) = 4;

// Bottom

Line Loop(5) = {1, 42, 21, 41};
Plane Surface(5) = 5;

Line Loop(6) = {42, 22, 43, 2};
Plane Surface(6) = 6;

Line Loop(7) = {3, 44, 23, 43};
Plane Surface(7) = 7;

Line Loop(8) = {4, 45, 24, 44};
Plane Surface(8) = 8;

Line Loop(9) = {5, 46, 25, 45};
Plane Surface(9) = 9;

Line Loop(10) = {46, 26, 47, 6};
Plane Surface(10) = 10;

Line Loop(11) = {7, 48, 27, 47};
Plane Surface(11) = 11;

Line Loop(12) = {8, 49, 28, 48};
Plane Surface(12) = 12;

Line Loop(13) = {9, 50, 29, 49};
Plane Surface(13) = 13;

// Top parts

Line Loop(14) = {59, 19, 39, 60};
Plane Surface(14) = 14;

Line Loop(23) = {38, 58, 18, 59};
Plane Surface(23) = 23;

Line Loop(16) = {17, 57, 37, 58};
Plane Surface(16) = 16;

Line Loop(17) = {57, 36, 56, 16};
Plane Surface(17) = 17;

Line Loop(18) = {15, 55, 35, 56};
Plane Surface(18) = 18;

Line Loop(19) = {14, 54, 34, 55};
Plane Surface(19) = 19;

Line Loop(20) = {13, 53, 33, 54};
Plane Surface(20) = 20;

Line Loop(21) = {53, 32, 52, 12};
Plane Surface(21) = 21;

Line Loop(22) = {11, 51, 31, 52};
Plane Surface(22) = 22;

// Total Surface

Surface Loop(30) = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16, 17, 18, 19, 20, 21, 22, 23};

 Volume(1) = {30};
//--------
// Physical Line("ABCI") = 40;
// Physical Line("ABCO") = 30;
// Physical Curve("Dirichlet") = {21, 22, 23, 24, 25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 36, 37, 38, 39};
// Physical Surface("Standard") = 1;

Physical Surface("Dirichlet") = {1, 2, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16, 17, 18, 19, 20, 21, 22, 23};
Physical Surface("ABCI") = 3;
Physical Surface("ABCO") = 4;

Mesh.CharacteristicLengthExtendFromBoundary = 2;
Mesh.CharacteristicLengthFactor = 0.05; // Set a global characteristic length factor (relative to the bounding box size)
Mesh.CharacteristicLengthMin = 0.01; // Set minimum mesh element size
Mesh.CharacteristicLengthMax = 0.1; // Set maximum mesh element size
//Mesh.Algorithm = 7; // standard should be 2
Mesh.Algorithm3D = 4;
Mesh.ElementOrder = 1;
Mesh.SaveAll = 1;
Mesh 3;
// Mesh.Refine = 1;
// Mesh.AnisotropicAlgorithm = 6; // Choose anisotropic algorithm
// Mesh.AnisotropicMax = 0.05; // Set maximum element size
// Mesh.AnisotropicMin = 0.01; // Set minimum element size

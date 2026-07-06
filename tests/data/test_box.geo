SetFactory("Built-in");

lc = 0.05;

// Points
Point(1) = {0.0, 0.0, 0.0, lc};
Point(2) = {0.1, 0.0, 0.0, lc};
Point(3) = {0.1, 0.1, 0.0, lc};
Point(4) = {0.0, 0.1, 0.0, lc};

Point(5) = {0.0, 0.0, 0.2, lc};
Point(6) = {0.1, 0.0, 0.2, lc};
Point(7) = {0.1, 0.1, 0.2, lc};
Point(8) = {0.0, 0.1, 0.2, lc};

// Lines (bottom)
Line(1) = {1,2};
Line(2) = {2,3};
Line(3) = {3,4};
Line(4) = {4,1};

// Lines (top)
Line(5) = {5,6};
Line(6) = {6,7};
Line(7) = {7,8};
Line(8) = {8,5};

// Vertical edges
Line(9)  = {1,5};
Line(10) = {2,6};
Line(11) = {3,7};
Line(12) = {4,8};

// Surfaces
Line Loop(101) = {1,2,3,4};            // bottom loop
Plane Surface(101) = {101};            // bottom surface (z=0)

Line Loop(102) = {5,6,7,8};
Plane Surface(102) = {102};            // top surface (z=0.2)

// sides
Line Loop(103) = {1,10,-5,-9};
Plane Surface(103) = {103};

Line Loop(104) = {2,11,-6,-10};
Plane Surface(104) = {104};

Line Loop(105) = {3,12,-7,-11};
Plane Surface(105) = {105};

Line Loop(106) = {4,9,-8,-12};
Plane Surface(106) = {106};

// Surface loop and volume
Surface Loop(1) = {101,102,103,104,105,106};
Volume(1) = {1};

// Physical groups
Physical Surface("ABCI")     = {101};               // bottom
Physical Surface("ABCO")     = {102};               // top
Physical Surface("Dirichlet") = {103,104,105,106};  // side walls
Physical Volume("Omega")     = {1};

// Mesh options (optional)
Mesh.MeshDimension = 3;
Mesh.ElementOrder = 1;
Mesh.SaveAll = 1;

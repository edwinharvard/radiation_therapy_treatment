# Define rows, columns, and beams parameters and sets
param num_rows integer >= 1;
param num_columns integer >= 1;
param num_beams integer >= 1;
set ROWS := 1 .. num_rows;      				
set COLUMNS := 1 .. num_columns;
set BEAMS := 1 .. num_beams;
param Z1 default Infinity;

# Define tumor and critical areas parameters and sets
param tumor {ROWS, COLUMNS} integer, >= 0, <= 1;
param critical {ROWS, COLUMNS} integer, >= 0, <= 1;           
set T := {i in ROWS, j in COLUMNS: tumor[i,j] = 1};		
set C := {i in ROWS, j in COLUMNS: critical[i,j] = 1};

# More parameters
param b {BEAMS, ROWS, COLUMNS} >= 0, <= 1;   			# beam coefficient
param m >= 0;                   						# min intensity required for tumor cells
param M >= 0;                  		 					# max intensity allowed at critical cells

# Decision Variables
var x {k in BEAMS} >= 0;       					 		# beam intensities
# Slack variables for adjustment
var eplus  {i in ROWS, j in COLUMNS} >= 0;  			# epsilon+ for critical points
var eminus {i in ROWS, j in COLUMNS} >= 0;  			# epsilon- for tumor points

# Stage 1 Objective: minimize total slack
minimize Stage1_Obj:
    sum {i in ROWS, j in COLUMNS: (i,j) in C} eplus[i,j] + sum {i in ROWS, j in COLUMNS: (i,j) in T} eminus[i,j];

# Stage 1 Constraints
subject to Critical_Limit_Stage1 {(i,j) in C}:
    sum {k in BEAMS} x[k] * b[k,i,j] <= M + eplus[i,j];

subject to Tumor_Min_Stage1 {(i,j) in T}:
    sum {k in BEAMS} x[k] * b[k,i,j] >= m - eminus[i,j];
    
# Stage 2 Objective: minimize beam intensities
minimize Stage2_Obj:
    sum {k in BEAMS} x[k];
 
# Stage 2 Constraints   
subject to Critical_Limit_Stage2 {(i,j) in C}:
    sum {k in BEAMS} x[k] * b[k,i,j] <= M + eplus[i,j];

subject to Tumor_Min_Stage2 {(i,j) in T}:
    sum {k in BEAMS} x[k] * b[k,i,j] >= m - eminus[i,j];

subject to Epsilon_Budget:
    sum {i in ROWS, j in COLUMNS: (i,j) in C} eplus[i,j] +
    sum {i in ROWS, j in COLUMNS: (i,j) in T} eminus[i,j] <= Z1;
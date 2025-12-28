# Define rows, columns, and beams parameters and sets
param num_rows integer >= 1;
param num_columns integer >= 1;
param num_beams integer >= 1;
set ROWS := 1 .. num_rows;      				
set COLUMNS := 1 .. num_columns;
set BEAMS := 1 .. num_beams;
param Z1 default Infinity;
set D := -1..1;  # offset range for a particular pixel, to find the pixels bordering a critical area

# Define tumor and critical areas parameters and sets
param tumor {ROWS, COLUMNS} integer, >= 0, <= 1;
param critical {ROWS, COLUMNS} integer, >= 0, <= 1;           
set T := {i in ROWS, j in COLUMNS: tumor[i,j] = 1};		
set C := {i in ROWS, j in COLUMNS: critical[i,j] = 1};
set E := {i in ROWS, j in COLUMNS : # index the edge set, by (i,j)
     critical[i,j] != 1 # for a cell to be in the edge set it cannot be in the critical area
     and sum {di in D, dj in D : (i+di) in ROWS and (j+dj) in COLUMNS}
         critical[i+di, j+dj] >= 1}; # this is similar to this weeks class, if any one of the bordering cells are critical, then this is an edge cell 
# Used offset region like the sprinkler problem to ensure we don't get index out of bounds

# More parameters
param b {BEAMS, ROWS, COLUMNS} >= 0, <= 1;   			# beam coefficient
param m >= 0;                   						# min intensity required for tumor cells
param M >= 0;                  		 					# max intensity allowed at critical cells
param p >= 0;                   						# penalty for hitting cells that border critical cells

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
    
# Stage 2 Objective: minimize beam intensities and the penalty for hitting the edge regions of critical areas
minimize Stage2_Obj:
    sum {k in BEAMS} x[k] +  p * sum {i in ROWS, j in COLUMNS, k in BEAMS: (i, j) in E} x[k] * b[k,i,j]; # only apply the penalty to cells in the edge set
 
 
# constraints are the same as part b for stage 2 
# Stage 2 Constraints   
subject to Critical_Limit_Stage2 {(i,j) in C}:
    sum {k in BEAMS} x[k] * b[k,i,j] <= M + eplus[i,j];

subject to Tumor_Min_Stage2 {(i,j) in T}:
    sum {k in BEAMS} x[k] * b[k,i,j] >= m - eminus[i,j];

subject to Epsilon_Budget:
    sum {i in ROWS, j in COLUMNS: (i,j) in C} eplus[i,j] +
    sum {i in ROWS, j in COLUMNS: (i,j) in T} eminus[i,j] <= Z1;
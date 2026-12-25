/**************************************************************
 * This code is meant for solving the Eshelby problem for general
 * ellipsoids in cases the elastic properties are not isotropic.
 * Note that in the case of inhomogeneities, the calculations
 * are carried out assuming the matrix to be isotropic and
 * as indicated in p. 187 of Mura, the Cijkl and Sklmn
 * are taken for the isotropic matrix. Hence, it is not part
 * of this code.
 *
 * Copyright (C) 2026 M P Gururajan
 *
 *  This program is free software: you can redistribute it and/or modify 
 *  it under the terms of the GNU General Public License as published by 
 *  the Free Software Foundation, either version 3 of the License, or (at 
 *  your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful, but 
 *  WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY 
 *  or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for 
 *  more details.
 *
 *  You should have received a copy of the GNU General Public License along with 
 *  this program. If not, see <https://www.gnu.org/licenses/>.
 *
 *  **************************************************************/

#include<stdio.h>
#include<stdlib.h>
#include<math.h>

#include<time.h>
#include<string.h>

#include<gsl/gsl_integration.h>

#include "../headers/functions.h"

int main(void){

FILE *fpr, *fpw;
FILE *fp;

char ProbType[10];

double a[3];
double C11m, C22m, C33m, C23m, C13m, C12m, C44m, C55m, C66m;
double Eig[3][3];

time_t timestamp = time(NULL);

int i1, i2, i3, i4, i5, i6;
double Cm[3][3][3][3];

double xi[3], zeta[3], omega;
double K[3][3],N[3][3],D;
int epsilonLC[3][3][3];
double G[3][3][3][3];
double zetaprime[3];
double Y;
double z1[3], z2[3], z3[3];
double A[3][3];
double EigStr[3][3];
double LI[3][3][3][3];

double tmp1;

double zetalow = -1.0;
double zetahigh = 1.0;
double omegalow = 0;
double omegahigh = 2*M_PI;
int n, m;

double S[3][3][3][3];
double So[3][3][3][3];
double So2[3][3][3][3];

int INDEX1, INDEX2;

int INDEX3;
double dx, dy, dz;
int NN = 100;
double x[3];
double y[3];

double tmp2, tmp3;

char POS;

double stress[3][3], strain[3][3];
double u[3][3];

/*Gaussian quadrature: integration related */

fp = fopen("output/StressStrain.dat","w");

fpw = fopen("output/Log.txt","w");
fprintf(fpw,"Program InhomInclAniso.c. Executed at %s\n\n",ctime(&timestamp));


fpr = fopen("input/GaussLegendre","r");
if(fscanf(fpr,"%d%d",&n,&m) != 2){
printf("Not able to read the number of integration points for the Gauss-Legendre integration\n");
printf("EXITing\n");
}
fclose(fpr);

fprintf(fpw,"The Gauss-Legendre integration orders: n = %d;\t m = %d\n",n,m);
fprintf(fpw,"For zeta3 and omega, respectively");


gsl_integration_glfixed_table *table1 = gsl_integration_glfixed_table_alloc(n);
gsl_integration_glfixed_table *table2 = gsl_integration_glfixed_table_alloc(m);

double *Xi = malloc(n * sizeof(double));
double *Wi = malloc(n * sizeof(double));
double *Yj = malloc(m * sizeof(double));
double *Wj = malloc(m * sizeof(double));

/* Read the data and start writing the log file */


fpr = fopen("input/EllipseSemiAxes","r");
for(i1=0; i1<3; ++i1){
if( fscanf(fpr,"%le",&a[i1]) != 1)
printf("Problem in reading the semi axes of the ellipse\n");
}
fclose(fpr);

fpr = fopen("input/Moduli","r");
if( fscanf(fpr,"%le%le%le",&C11m,&C22m,&C33m) != 3)
printf("Could not read the C11 family elastic moduli of the matrix phase\n");
if( fscanf(fpr,"%le%le%le",&C23m,&C13m,&C12m) != 3)
printf("Could not read the C12 family elastic moduli of the matrix phase\n");
if( fscanf(fpr,"%le%le%le",&C44m,&C55m,&C66m) != 3)
printf("Could not read the C44 family elastic moduli of the matrix phase\n");
fclose(fpr);

fpr = fopen("input/EigenStrain","r");
for(i1=0; i1<3; ++i1){
if(fscanf(fpr,"%le",&Eig[i1][i1]) != 1)
printf("Could not read the eigen strains\n");;
}
if (fscanf(fpr,"%le%le%le",&Eig[1][2],&Eig[0][2],&Eig[0][1]) != 3)
printf("Could not read the off-diagonal elements of the eigen strain\n");
fclose(fpr);

Eig[1][0] = Eig[0][1];
Eig[2][0] = Eig[0][2];
Eig[2][1] = Eig[1][2];


for(i1=0; i1<3; ++i1){
fprintf(fpw,"a[%d] = %le\t",i1,a[i1]);
}
fprintf(fpw,"\n\n");

fprintf(fpw,"Elastic moduli\n");
fprintf(fpw,"C11m = %le\t C22m = %le\t C33m = %le\n",C11m,C22m,C33m);
fprintf(fpw,"C23m = %le\t C13m = %le\t C12m = %le\n",C23m,C13m,C12m);
fprintf(fpw,"C44m = %le\t C55m = %le\t C66m = %le\n",C44m,C55m,C66m);
fprintf(fpw,"\n\n");

fprintf(fpw,"Eigenstrain\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
fprintf(fpw,"%le\t",Eig[i1][i2]);
}
fprintf(fpw,"\n");
}
fprintf(fpw,"\n\n");

/* Let us make the moduli matrices */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
Cm[i1][i2][i3][i4] = 0.0;
}}}}

Cm[0][0][0][0] = C11m;
Cm[1][1][1][1] = C22m;
Cm[2][2][2][2] = C33m;
Cm[1][1][2][2] = Cm[2][2][1][1] = C23m;
Cm[0][0][2][2] = Cm[2][2][0][0] = C13m;
Cm[0][0][1][1] = Cm[1][1][0][0] = C12m;
Cm[1][2][1][2] = Cm[1][2][2][1] = Cm[2][1][1][2] = Cm[2][1][2][1] = C44m;
Cm[0][2][0][2] = Cm[0][2][2][0] = Cm[2][0][0][2] = Cm[2][0][2][0] = C55m;
Cm[0][1][0][1] = Cm[0][1][1][0] = Cm[1][0][0][1] = Cm[1][0][1][0] = C66m;

fprintf(fpw,"Cm\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
if(Cm[i1][i2][i3][i4] != 0) fprintf(fpw,"%d %d %d %d %le\n",i1,i2,i3,i4, Cm[i1][i2][i3][i4]);
}}}}
fprintf(fpw,"\n\n");

/* Let us define the Levi-Civita anti-symmetric tensor */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
epsilonLC[i1][i2][i3] = 0;
}}}

epsilonLC[0][1][2] = 1;
epsilonLC[1][2][0] = 1;
epsilonLC[2][0][1] = 1;
epsilonLC[0][2][1] = -1;
epsilonLC[2][1][0] = -1;
epsilonLC[1][0][2] = -1;

/* Let us calculate the Eshelby tensor: meant for the interior points */
/* For constant eigenstrain, this is a a constant and has to be calculated */
/* using numerical integration -- using Gauss-Legendre quadrature in our case */

/* Initialise S */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
S[i1][i2][i3][i4]= 0.0;
}}}}

/* Define the abscissae (nodes) and weights */

for(i1=0; i1<n; ++i1){
gsl_integration_glfixed_point(zetalow,zetahigh,i1,&Xi[i1],&Wi[i1],table1);
}
for(i1=0; i1<m; ++i1){
gsl_integration_glfixed_point(omegalow,omegahigh,i1,&Yj[i1],&Wj[i1],table2);
}

/* Summations for the integration */

for(INDEX1=0; INDEX1 < n; ++INDEX1){
for(INDEX2=0; INDEX2 < m; ++INDEX2){

/* Let us choose the third component of zeta and an angle */

zeta[2] = Xi[INDEX1];
omega = Yj[INDEX2];

/* Let us define the remaining components of zeta, and, xi */ 

zeta[0] = sqrt(1-zeta[2]*zeta[2])*cos(omega);
zeta[1] = sqrt(1-zeta[2]*zeta[2])*sin(omega);

/*
fprintf(fpw,"zeta:\t%le\t%le\t%le\tomega:\t%le\n",zeta[0],zeta[1],zeta[2],omega);
fprintf(fpw,"\n\n");
*/

for(i1=0; i1<3; ++i1){
xi[i1] = zeta[i1]/a[i1];
}
/*
fprintf(fpw,"xi:\t%le\t%le\t%le\n",xi[0],xi[1],xi[2]);
fprintf(fpw,"\n\n");
*/

/* Let us evaluate the K, N and D */

/* Initialise */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
K[i1][i2] = N[i1][i2] = 0.0;
}}
D = 0.0;

/* Compute: first the acoustic tensor K  */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
K[i1][i3] = K[i1][i3] + Cm[i1][i2][i3][i4]*xi[i2]*xi[i4];
}}}}

/*
fprintf(fpw,"K\n");
fprintf(fpw,"\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
fprintf(fpw,"%le\t",K[i1][i2]);
}
fprintf(fpw,"\n");
}
fprintf(fpw,"\n\n");
*/

/* Compute: The co-factors N */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
for(i5=0; i5<3; ++i5){
for(i6=0; i6<3; ++i6){
N[i1][i2] = N[i1][i2] + 0.5*epsilonLC[i1][i3][i4]*epsilonLC[i2][i5][i6]*K[i3][i5]*K[i4][i6];
}}}}}}

/*
fprintf(fpw,"N\n");
fprintf(fpw,"\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
fprintf(fpw,"%le\t",N[i1][i2]);
}
fprintf(fpw,"\n");
}
fprintf(fpw,"\n\n");
*/

/* Compute: the determinant D */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
D = D + epsilonLC[i1][i2][i3]*K[i1][0]*K[i2][1]*K[i3][2];
}}}

/*
fprintf(fpw,"D: %le\n",D);
fprintf(fpw,"\n\n");
*/

/* Initialise the G */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
G[i1][i2][i3][i4] = 0.0;
}}}}

/* Calculate G */

tmp1 = 1./D;

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
G[i1][i2][i3][i4] = tmp1*N[i3][i4]*xi[i1]*xi[i2];
}}}}

/*
fprintf(fpw,"G\n");
fprintf(fpw,"\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
if(G[i1][i2][i3][i4] != 0) fprintf(fpw,"%d %d %d %d %le\n",i1,i2,i3,i4,G[i1][i2][i3][i4]);
}}}}
fprintf(fpw,"\n\n");
*/

/* Integrate to obtain S */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
for(i5=0; i5<3; ++i5){
for(i6=0; i6<3; ++i6){
S[i1][i2][i3][i4] = S[i1][i2][i3][i4] + Cm[i5][i6][i3][i4]*Wi[INDEX1]*Wj[INDEX2]*(G[i1][i5][i2][i6]+G[i2][i5][i1][i6]);
}}}}}}


}}

/* Scale the tensor and print */

fprintf(fpw,"Eshelby tensor S\n");
fprintf(fpw,"\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
S[i1][i2][i3][i4] = S[i1][i2][i3][i4]/(8*M_PI);
if(S[i1][i2][i3][i4] != 0) fprintf(fpw,"%d %d %d %d %le\n",i1,i2,i3,i4,S[i1][i2][i3][i4]);
}}}}
fprintf(fpw,"\n\n");

dz = a[2]/NN;
dy = a[1]/NN;
dx = a[0]/NN;

for(INDEX3=0; INDEX3 < 10*NN+1; ++INDEX3){

/* Identify the point for evaluation */
x[0] = 0.0 +  (double) INDEX3*dx; 
x[1] = 0.0;
x[2] = 0.0;
/* + (double) INDEX3*dz; */

fprintf(fp,"%le\t%le\t%le\t",x[0],x[1],x[2]);
fprintf(fpw,"The point: %le\t%le\t%le\t",x[0],x[1],x[2]);

if( x[0]*x[0]/(a[0]*a[0]) + x[1]*x[1]/(a[1]*a[1]) + x[2]*x[2]/(a[2]*a[2]) <= 1.0){
POS = 'I';
fprintf(fpw,"This is an interior point\n");
}
else{ 
POS = 'O';
fprintf(fpw,"This is an exterior point\n");
}
fprintf(fpw,"\n\n");

/* Initialisation of the stress and strain tensors */
/* We also initialise the eigenstress tensor which is needed in case the point is outside */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
stress[i1][i2] = 0.0;
strain[i1][i2] = 0.0;
EigStr[i1][i2] = 0.0;
}}

/* Let us calculate the eigenstress */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
EigStr[i1][i2] = EigStr[i1][i2] + Cm[i1][i2][i3][i4]*Eig[i3][i4] ;
}}}}

if(POS == 'I'){

/* Calculate the strains */
/* For interior points, elastic strain = S*eigenstrain - eigenstrain */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
strain[i1][i2] = strain[i1][i2] + S[i1][i2][i3][i4]*Eig[i3][i4] ;
}}}}

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
strain[i1][i2] = strain[i1][i2]-Eig[i1][i2];
}}
}

else if(POS == 'O'){


/* For exterior points: we calculate u_{i,j} directly and evaluate strain from the same! */

/* Let us initialise as well as define the y-vector */

for(i1=0; i1<3; ++i1){
y[i1] = x[i1]/a[i1];
for(i2=0; i2<3; ++i2){
u[i1][i2] = 0.0;
}}

/* Let us calculate the modulus of the point vector */

Y = sqrt(y[0]*y[0]+y[1]*y[1]+y[2]*y[2]);
fprintf(fpw,"Y: %le\n",Y);

/* The abscissae and weights are to be defined using the modulus of the point vector */

tmp1 = 1./Y;
fprintf(fpw,"Integration limits: %le\t%le\n",-1/Y,1/Y);

for(i1=0; i1<n; ++i1){
gsl_integration_glfixed_point(-tmp1,tmp1,i1,&Xi[i1],&Wi[i1],table1);
}

/* zetaprime_3 direction is the direction of the point */
/* Note that this is a unit vector */
/* We consider it as (0 0 1) direction */
/* Let us find the components of zetaprime_3 in zeta frame of reference */

for(i1=0; i1<3; ++i1){
z3[i1] = y[i1]/Y;
/*
fprintf(fpw,"z3[%d]: %le\t",i1,z3[i1]);
*/
}
/*
fprintf(fpw,"\n\n");
*/

/* Let us find the two vectors perpendicular to the zetaprime_3 direction; (1 0 0) and (0 1 0) */
/* We need the components of these two vectors in zeta frame of reference  */

if(z3[0] != 0){
	if(z3[1] == 0 && z3[2] == 0){
		z2[0] = 0.0;
		z2[1] = 1.0;
		z2[2] = 0.0;
		z1[0] = 0.0;
		z1[1] = 0.0;
		z1[2] = 1.0;
	}
	else{
		z2[0] = 0.0;
		z2[1] = z3[2];
		z2[2] = -z3[1];
		z1[0] = z2[1]*z3[2]-z3[1]*z2[2];
		z1[1] = -z2[0]*z3[2]+z3[0]*z2[2];
		z1[2] = z2[0]*z3[1]-z3[0]*z2[1];
	}}
else if(z3[1] != 0){
	if(z3[0] == 0 && z3[2] == 0){
		z2[0] = 1.0;
		z2[1] = 0.0;
		z2[2] = 0.0;
		z1[0] = 0.0;
		z1[1] = 0.0;
		z1[2] = 1.0;
	}
	else{
		z2[0] = 0.0;
		z2[1] = z3[2];
		z2[2] = -z3[1];
		z1[0] = z2[1]*z3[2]-z3[1]*z2[2];
		z1[1] = -z2[0]*z3[2]+z3[0]*z2[2];
		z1[2] = z2[0]*z3[1]-z3[0]*z2[1];
	}}
else if(z3[2] != 0){
	if(z3[0] == 0 && z3[2] == 0){
		z2[0] = 1.0;
		z2[1] = 0.0;
		z2[2] = 0.0;
		z1[0] = 0.0;
		z1[1] = 1.0;
		z1[2] = 0.0;
	}
	else{
		z2[0] = 0.0;
		z2[1] = z3[2];
		z2[2] = -z3[1];
		z1[0] = z2[1]*z3[2]-z3[1]*z2[2];
		z1[1] = -z2[0]*z3[2]+z3[0]*z2[2];
		z1[2] = z2[0]*z3[1]-z3[0]*z2[1];
}}

/*
fprintf(fpw,"z2[0]: %le\t",z2[0]);
fprintf(fpw,"z2[1]: %le\t",z2[1]);
fprintf(fpw,"z2[2]: %le\n",z2[2]);
fprintf(fpw,"z1[0]: %le\t",z1[0]);
fprintf(fpw,"z1[1]: %le\t",z1[1]);
fprintf(fpw,"z1[2]: %le\n",z1[2]);
fprintf(fpw,"\n\n");
*/

/* Let us calculate the direction cosines */
/* This is ad hoc. This matrix needs careful construction */

A[0][0] = z1[0];
A[0][1] = z2[0];
A[0][2] = z3[0];
A[1][0] = z1[1];
A[1][1] = z2[1];
A[1][2] = z3[1];
A[2][0] = z1[2];
A[2][1] = z2[2];
A[2][2] = z3[2];

/*
fprintf(fpw,"\n\nA: the transformation matrix\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
fprintf(fpw,"%le\t",A[i1][i2]);
}
fprintf(fpw,"\n");
}
*/

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
So[i1][i2][i3][i4]= 0.0;
}}}}

/* Summations for the surface integration */

for(INDEX1=0; INDEX1 < n; ++INDEX1){
for(INDEX2=0; INDEX2 < m; ++INDEX2){

/* Let us choose the third component of zeta and an angle */

zetaprime[2] = Xi[INDEX1];
omega = Yj[INDEX2];

/* Let us define the remaining components of zeta, and, xi */ 

zetaprime[0] = sqrt(1-zetaprime[2]*zetaprime[2])*cos(omega);
zetaprime[1] = sqrt(1-zetaprime[2]*zetaprime[2])*sin(omega);

/*
fprintf(fpw,"zeta:\t%le\t%le\t%le\tomega:\t%le\n",zeta[0],zeta[1],zeta[2],omega);
fprintf(fpw,"\n\n");
*/

for(i1=0; i1<3; ++i1){
zeta[i1] = 0.0;
}

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
zeta[i1] = zeta[i1] + A[i1][i2]*zetaprime[i2];
}}

for(i1=0; i1<3; ++i1){
xi[i1] = zeta[i1]/a[i1];
}

/*
fprintf(fpw,"xi:\t%le\t%le\t%le\n",xi[0],xi[1],xi[2]);
fprintf(fpw,"\n\n");
*/

/* Let us evaluate the K, N and D */

/* Initialise */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
N[i1][i2] = 0.0;
K[i1][i2] = 0.0;
}}
D = 0.0;

/* Compute: first the acoustic tensor K  */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
K[i1][i3] = K[i1][i3] + Cm[i1][i2][i3][i4]*xi[i2]*xi[i4];
}}}}

/*
fprintf(fpw,"K\n");
fprintf(fpw,"\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
fprintf(fpw,"%le\t",K[i1][i2]);
}
fprintf(fpw,"\n");
}
fprintf(fpw,"\n\n");
*/

/* Compute: The co-factors N */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
for(i5=0; i5<3; ++i5){
for(i6=0; i6<3; ++i6){
N[i1][i2] = N[i1][i2] + 0.5*epsilonLC[i1][i3][i4]*epsilonLC[i2][i5][i6]*K[i3][i5]*K[i4][i6];
}}}}}}

/*
fprintf(fpw,"N\n");
fprintf(fpw,"\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
fprintf(fpw,"%le\t",N[i1][i2]);
}
fprintf(fpw,"\n");
}
fprintf(fpw,"\n\n");
*/

/* Compute: the determinant D */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
D = D + epsilonLC[i1][i2][i3]*K[i1][0]*K[i2][1]*K[i3][2];
}}}

/*
fprintf(fpw,"D: %le\n",D);
fprintf(fpw,"\n\n");
*/

/* Initialise the G */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
G[i1][i2][i3][i4] = 0.0;
}}}}

/* Calculate integrand and add */

tmp1 = 1./D;

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
G[i1][i2][i3][i4] = G[i1][i2][i3][i4] + tmp1*N[i1][i3]*xi[i4]*xi[i2];
}}}}

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
for(i5=0; i5<3; ++i5){
for(i6=0; i6<3; ++i6){
So[i1][i2][i3][i4] = So[i1][i2][i3][i4] + Cm[i5][i6][i3][i4]*G[i1][i5][i6][i2]*Wi[INDEX1]*Wj[INDEX2];
}}}}}}

/*
fprintf(fpw,"G\n");
fprintf(fpw,"\n\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
if(G[i1][i2][i3][i4] != 0) fprintf(fpw,"%d %d %d %d %le\n",i1,i2,i3,i4,G[i1][i2][i3][i4]);
}}}}
fprintf(fpw,"\n\n");
*/

}}


tmp1 = 1./(4*M_PI);
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
u[i1][i2] = u[i1][i2] + tmp1*So[i1][i2][i3][i4]*Eig[i3][i4];
}}}}

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
So2[i1][i2][i3][i4]= 0.0;
}}}}

/* Summation for the line integral */

for(INDEX2=0; INDEX2 < m; ++INDEX2){

zetaprime[2] = 1./Y;
omega = Yj[INDEX2];

/* Let us define the remaining components of zeta, and, xi */ 

zetaprime[0] = sqrt(1-zetaprime[2]*zetaprime[2])*cos(omega);
zetaprime[1] = sqrt(1-zetaprime[2]*zetaprime[2])*sin(omega);

for(i1=0; i1<3; ++i1){
zeta[i1] = 0.0;
}

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
zeta[i1] = zeta[i1] + A[i1][i2]*zetaprime[i2];
}}

for(i1=0; i1<3; ++i1){
xi[i1] = zeta[i1]/a[i1];
}

/* Let us evaluate the K, N and D */

/* Initialise */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
N[i1][i2] = 0.0;
K[i1][i2] = 0.0;
}}
D = 0.0;

/* Compute: first the acoustic tensor K  */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
K[i1][i3] = K[i1][i3] + Cm[i1][i2][i3][i4]*xi[i2]*xi[i4];
}}}}

/* Compute: The co-factors N */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
for(i5=0; i5<3; ++i5){
for(i6=0; i6<3; ++i6){
N[i1][i2] = N[i1][i2] + 0.5*epsilonLC[i1][i3][i4]*epsilonLC[i2][i5][i6]*K[i3][i5]*K[i4][i6];
}}}}}}

/* Compute: the determinant D */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
D = D + epsilonLC[i1][i2][i3]*K[i1][0]*K[i2][1]*K[i3][2];
}}}

/* Initialise the line integral LI */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
LI[i1][i2][i3][i4] = 0.0;
}}}}

/* Calculate integrand and add */

tmp1 = 1./D;

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
LI[i1][i2][i3][i4] = LI[i1][i2][i3][i4] + tmp1*N[i1][i3]*xi[i4]*xi[i2]*zetaprime[2];
}}}}

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
for(i5=0; i5<3; ++i5){
for(i6=0; i6<3; ++i6){
So2[i1][i2][i3][i4] = So2[i1][i2][i3][i4] + Cm[i5][i6][i3][i4]*LI[i1][i5][i6][i2]*Wj[INDEX2];
}}}}}}
}


tmp1 = 1./(2*M_PI);

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
u[i1][i2] = u[i1][i2] - tmp1*So2[i1][i2][i3][i4]*Eig[i3][i4];
}}}}


/* Evaluate u_{i,j} */

/*
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
u[i1][i2] = u[i1][i2] + EigStr[i3][i4]*G[i1][i3][i2][i4]/(4*M_PI) - EigStr[i3][i4]*LI[i1][i3][i2][i4]/(2*M_PI);
}}}}
*/

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
strain[i1][i2] = 0.5*(u[i1][i2]+u[i2][i1]);
}}

}

/* Evaluation of the stresses */

for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
for(i3=0; i3<3; ++i3){
for(i4=0; i4<3; ++i4){
stress[i1][i2] = stress[i1][i2] + Cm[i1][i2][i3][i4]*strain[i3][i4] ;
}}}}

fprintf(fpw,"Strains\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
fprintf(fpw,"%le\t",strain[i1][i2]);
}
fprintf(fpw,"\n");
}
fprintf(fpw,"\n\n");
fprintf(fpw,"Stresses\n");
for(i1=0; i1<3; ++i1){
for(i2=0; i2<3; ++i2){
fprintf(fpw,"%le\t",stress[i1][i2]);
}
fprintf(fpw,"\n");
}
fprintf(fpw,"\n\n");

fprintf(fp,"%le\t%le\t%le\t",strain[0][0],strain[1][1],strain[2][2]);
fprintf(fp,"%le\t%le\t%le\t",strain[1][2],strain[0][2],strain[0][1]);
fprintf(fp,"%le\t%le\t%le\t",stress[0][0],stress[1][1],stress[2][2]);
fprintf(fp,"%le\t%le\t%le\n",stress[1][2],stress[0][2],stress[0][1]);


}

fclose(fp);

timestamp = time(NULL);

fprintf(fpw,"Program InhomInclAniso.c. Execution completed at %s\n\n",ctime(&timestamp));
fclose(fpw);

return 0;
}



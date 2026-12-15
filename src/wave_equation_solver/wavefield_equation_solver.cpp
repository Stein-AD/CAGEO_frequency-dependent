/* 
This code is almost legacy, but it works.
Seismograms and wavefields doesn't provide
any scientific novelty to this work, so for
this part we use what we already have, even 
if the code is 20+ years old. Unfortunately,
source must be placed only inside grid nodes
and cannot be placed on boundary nodes.
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fcntl.h>
#include <iostream>
#include <sstream>
//#include <io.h>
//#include <sys\stat.h>
#include <malloc.h>
#include <string>


namespace Wave
{
void de_allocate(float**, int );

void run_wave_equation(
    int n, int m, int q,                  // grid nodes in x/z; time samples
    float tau, float h, float nu,         // time step; grid step; source frequency
    int index_xs, int index_zs,           // source grid indices
    int index_xr, int index_zr,           // first receiver grid indices
    int numb_rec,                         // number of receivers
    int h_rec_pts_x, int h_rec_pts_z,     // receiver increments in grid nodes
    int N_snaps,                          // number of snapshots
    const char* vel_file)                 // input velocity file
{
   float pi = 3.14159265358979f;

  float time_shift = 1/nu;

  long int   i, j, k, index_freq, X_rec, Z_rec;
  long  index2, ind1, index;   

   
   long N_frequency = 4; 

  float *Frequency =(float *) calloc( (N_frequency), sizeof(float));

  Frequency[0] = 1.0f;
  Frequency[1] = 5.0f;
  Frequency[2] = 10.0f;
  Frequency[3] = 20.0f;

  //========= FOR SNAPSHOTS ===========
  
   int *Snaps_number =(int *) calloc( (N_snaps), sizeof(int));

   for (int i = 0; i < 8001; i++)
   {
      // Snaps_number[i] = i + 1/tau/nu;
      Snaps_number[i] = i;
   }

   int flag_snap = 0;

   float *Snapshot =(float *) calloc(  n*m, sizeof(float)); 
   FILE *stream_snap=fopen("Snapshots_nu0=1.bin","wb");
   //=====================================


   float **u_0,**u_1,**u_2,**wf, **Arrival_Time, **Max_Ampl, **Arrival_Time_MaxAmpl;
   int   **Flag;    

   float  rrr, pp, c1, T_current, zuu, du0_tmp, Threshold ;

   Threshold = 0.00001f;


// --------------------------------
   float *impuls =(float *) calloc( q , sizeof(float)); // to store source wavelet
// --------------------------------
  int  ii;    
  

  long  N_D_row = m,         
        N_D_col = n,       
        step_x_in_D = 1,     // in pts.
	step_z_in_D = 1,
        index_X1_D = 0,      // in pts.
        index_Z1_D = 0; 
 

   float flag = 0;
   long kk = 0;

   float *U_real =(float *) calloc(  N_D_col*N_frequency*N_D_row, sizeof(float));
   float *U_imag =(float *) calloc(  N_D_col*N_frequency*N_D_row, sizeof(float));

   float *vel =(float *) calloc(m*n, sizeof(float));

   FILE *stream = fopen(vel_file,"rb");   
   
   float *transposed = (float*)malloc(n*m * sizeof(float));
   fread(transposed, sizeof(float), n*m, stream);
   fclose(stream);

   // Transpose the velocity grid from [x][z] to [z][x].
   for (int ix = 0; ix < n; ix++) {
      for (int iz = 0; iz < m; iz++) {
         vel[iz * n + ix] = transposed[ix * m + iz];
      }
   }
   free(transposed);
   for (int i = 0; i < 5; i++)
   {
      printf("vel[%d]: %f\n", n*m/5*i, vel[n*m/5*i]);
   }

   FILE *stream1 = fopen("Seism_CSG.bin","wb+");

   FILE *stream2 = fopen("x_real.bin","wb+");
   FILE *stream21 = fopen("x_imag.bin","wb+"); 


      u_0 = new float*[m];             // STEP 1: SET UP THE ROWS.
      u_1 = new float*[m];
      u_2 = new float*[m];
      Arrival_Time = new float*[m];     
      Arrival_Time_MaxAmpl = new float*[m];     
      Max_Ampl = new float*[m];     
      wf = new float*[q];

      Flag = new int*[m];

      for (j = 0; j < m; j++){
         u_0[j] = new float[n];        // STEP 2: SET UP THE COLUMNS
    	 u_1[j] = new float[n];
   	 u_2[j] = new float[n];
         Arrival_Time[j] = new float[n];
         Arrival_Time_MaxAmpl[j]= new float[n];
	 Max_Ampl[j] = new float[n];
         Flag[j] = new int[n];
      }

      for (j=0;j< q;j++){
         wf[j] = new float[numb_rec];
      }


   for ( i = 0; i < m; i++){
      for ( j = 0; j < n; j++){
         u_0[i][j] = 0.0f;               //---> ARBITRARY INITIALIZATION U_
         u_1[i][j] = 0.0f;
         u_2[i][j] = 0.0f;
	 Arrival_Time[i][j] = 0.0f;
         Arrival_Time_MaxAmpl[i][j] = 0.0f;
	 Max_Ampl[i][j] = 0.0f;
	 Flag[i][j] = 0;
      }
   }

   for (i = 0;i < q; i++){
       for (j = 0;j < numb_rec; j++){      //---> ARBITRARY INITIALIZATION WF
          wf[i][j]=0;        
       }
    }
  

// TIME STEPPING LOOP
    for ( k=0 ; k < q; k++)              // --- > time circle
    {
      for ( j=1; j < m-1; j++)
      {
         index = j*n;
         for ( i=1; i < n-1; i++)           // -- ATTENT.
         {
            ind1 = i + index;
            c1 = vel[ind1];

            u_2[j][i]=((tau*tau*c1*c1)/(h*h))*( u_1[j][i+1] + u_1[j][i-1] -
      	     4*u_1[j][i] + u_1[j+1][i] + u_1[j-1][i] ) + 2*u_1[j][i]-u_0[j][i];

                     
		   if( ( fabsf(u_2[j][i]) >= Threshold )&& (Flag[j][i]!=1) ){ // First arrival travel-times
		 	Arrival_Time[j][i] = k*tau;
			Flag[j][i] = 1;                               
		   }
                 
                   // Max Ampl travel-times
		   if( ( fabsf(u_2[j][i]) > Max_Ampl[j][i] ) ){
			Arrival_Time_MaxAmpl[j][i] = k*tau;				
			Max_Ampl[j][i] = fabsf(u_2[j][i]);
	           }



         }  // -- end   for  i  first      
      }     // -- end  for  j  first

      rrr=pi*pi*nu*nu*(tau*k-time_shift)*(tau*k-time_shift);
      pp=expf(-rrr);

      impuls[k] = (1-2*rrr)*pp;

      ind1 = index_xs + index_zs*n;
      c1 = vel[ind1];

      u_2[index_zs][index_xs]=((tau*tau*c1*c1)/(h*h))*( u_1[index_zs][index_xs+1] + u_1[index_zs][index_xs-1] -
       4*u_1[index_zs][index_xs] + u_1[index_zs+1][index_xs] + u_1[index_zs-1][index_xs] ) + 2*u_1[index_zs][index_xs]-u_0[index_zs][index_xs]
        + (1/(h*h))*(tau*tau*c1*c1)*(1-2*rrr)*pp;

// ----> boundary condition
      for(j=1; j < m - 1; j++)  // attention
      {

// ----> ABC X=0
         ind1 = j*n;
         c1 = vel[ind1];

         u_2[j][0] = (1/(tau*c1+h))*( tau*c1*(u_2[j][1]-u_0[j][1]+u_0[j][0]) -
                   h*(u_2[j][1]-2*(u_1[j][0]+u_1[j][1])+u_0[j][0]+u_0[j][1] )+
           (tau*tau*c1*c1)/(2*h)*(u_0[j+1][0]+u_2[j+1][1]-2*(u_0[j][0]+u_2[j][1]) +
                                  u_0[j-1][0]+u_2[j-1][1]) ) ;

// ---> ABC X = L
         ind1 = (j+1)*n - 1;
         c1 = vel[ind1];

         u_2[j][n-1] = (1/(tau*c1+h))*( tau*c1*(u_2[j][n-2]-u_0[j][n-2]+u_0[j][n-1]) -
                   h*(u_2[j][n-2]-2*(u_1[j][n-1]+u_1[j][n-2])+u_0[j][n-1]+u_0[j][n-2] )+
          (tau*tau*c1*c1)/(2*h)*(u_0[j+1][n-1]+u_2[j+1][n-2]-2*(u_0[j][n-1]+u_2[j][n-2]) +
                                  u_0[j-1][n-1]+u_2[j-1][n-2]) ) ;
      }      // end for j second

     for (i=1; i < n-1; i++) // attention !!!
     {

// ----> ABC Z=0

        c1 = vel[i];
    //    u_2[0][i] = 0;

       u_2[0][i] = (1/(tau*c1+h))*( tau*c1*(u_2[1][i]-u_0[1][i]+u_0[0][i]) -
                        h*(u_2[1][i]-2*(u_1[0][i]+u_1[1][i])+u_0[0][i]+u_0[1][i] )+
              (tau*tau*c1*c1)/(2*h)*(u_0[0][i+1]+u_2[1][i+1]-2*(u_0[0][i]+u_2[1][i]) +
                                     u_0[0][i-1]+u_2[1][i-1]) ) ;

// ----> ABC Z=H
        ind1 = i + (m-1)*n;
        c1 = vel[ind1];

        u_2[m-1][i] = (1/(tau*c1+h))*( tau*c1*(u_2[m-2][i]-u_0[m-2][i]+u_0[m-1][i]) -
               h*(u_2[m-2][i]-2*(u_1[m-1][i]+u_1[m-2][i])+u_0[m-1][i]+u_0[m-2][i] )+
             (tau*tau*c1*c1)/(2*h)*(u_0[m-1][i+1]+u_2[m-2][i+1]-2*(u_0[m-1][i]+u_2[m-2][i]) +
                                  u_0[m-1][i-1]+u_2[m-2][i-1]) ) ;
     }       // --- > end for i second

// --- > CORNERS
    c1 = vel[0];
    u_2[0][0]= (2*tau*c1*h/(4*tau*c1+3*h))*(-3/(2*tau*c1)*(u_2[1][0]+u_2[0][1]+u_2[1][1]-u_1[0][0]-
      u_1[1][0]-u_1[0][1]-u_1[1][1] )+
      (1/h)*( u_1[0][1]+u_1[1][1]+u_2[0][1]+u_2[1][1]-u_1[0][0]-u_1[1][0]-u_2[1][0] +
      u_1[1][0]+u_1[1][1]+u_2[1][0]+u_2[1][1] -u_1[0][0]-u_1[0][1]-u_2[0][1] ));

    c1 = vel[n-1];
    u_2[0][n-1]=(2*tau*c1*h/(4*tau*c1+3*h))*(-3/(2*tau*c1)*(u_2[1][n-1]+u_2[0][n-2]+u_2[1][n-2]-u_1[0][n-1]-
       u_1[1][n-1]-u_1[0][n-2]-u_1[1][n-2] )+
       (1/h)*( u_1[0][n-2]+u_1[1][n-2]+u_2[0][n-2]+u_2[1][n-2]-u_1[0][n-1]-u_1[1][n-1]-u_2[1][n-1] +
       u_1[1][n-1]+u_1[1][n-2]+u_2[1][n-1]+u_2[1][n-2] -u_1[0][n-1]-u_1[0][n-2]-u_2[0][n-2]));
//---------
    ind1 = (m-1)*n;
    c1 = vel[ind1];

    u_2[m-1][0] = (2*tau*c1*h/(4*tau*c1+3*h))*(-3/(2*tau*c1)*(u_2[m-2][0]+u_2[m-1][1]+u_2[m-2][1]-u_1[m-1][0]-
      u_1[m-2][0]-u_1[m-1][1]-u_1[m-2][1] )+
      (1/h)*( u_1[m-1][1]+u_1[m-2][1]+u_2[m-1][1]+u_2[m-2][1]-u_1[m-1][0]-u_1[m-2][0]-u_2[m-2][0] +
      u_1[m-2][0]+u_1[m-2][1]+u_2[m-2][0]+u_2[m-2][1] -u_1[m-1][0]-u_1[m-1][1]-u_2[m-1][1] ));

    ind1 = n-1 + (m-1)*n;
    c1 = vel[ ind1 ] ;

    u_2[m-1][n-1]=(2*tau*c1*h/(4*tau*c1+3*h))*(-3/(2*tau*c1)*(u_2[m-2][n-1]+u_2[m-1][n-2]+u_2[m-2][n-2]-u_1[m-1][n-1]-
       u_1[m-2][n-1]-u_1[m-1][n-2]-u_1[m-2][n-2] )+
       (1/h)*( u_1[m-1][n-2]+u_1[m-2][n-2]+u_2[m-1][n-2]+u_2[m-2][n-2]-u_1[m-1][n-1]-u_1[m-2][n-1]-u_2[m-2][n-1] +
       u_1[m-2][n-1]+u_1[m-2][n-2]+u_2[m-2][n-1]+u_2[m-2][n-2] -u_1[m-1][n-1]-u_1[m-1][n-2]-u_2[m-1][n-2]));


   // =================== FT <time> --> <freq.> =====================
   zuu = flag/5;
   if(  ceilf(zuu) == (zuu)  ){

         T_current = kk*(5*tau);

         for ( j = 0; j < N_D_row; j++){

		  for ( i = 0; i < N_D_col; i++) {
		        index = i + j*N_D_col;
			     
		        for ( ii=0; ii < N_frequency; ii++) {
				index_freq = index + ii*N_D_col*N_D_row;    

				 U_real[index_freq] = U_real[index_freq] + 
							(1/(h*h))*(1.0f/(sqrtf(2*pi)))*(5*tau)*u_2[index_Z1_D+j*(step_z_in_D)][index_X1_D+i*(step_x_in_D)]*cosf(2*pi*Frequency[ii]*T_current);

                                 U_imag[index_freq] = U_imag[index_freq] + 
							(1/(h*h))*(1.0f/(sqrtf(2*pi)))*(5*tau)*u_2[index_Z1_D+j*(step_z_in_D)][index_X1_D+i*(step_x_in_D)]*sinf(2*pi*Frequency[ii]*T_current);

			     }             
	          }
	}
        kk=kk+1;
 }



    // =========== FOR SNAPSHOTS ===============
	if (k==Snaps_number[flag_snap]){
           for ( j=0; j < m; j++){
             for ( i=0; i < n; i++){
                 index = i + j*n;
                 Snapshot[index] = u_2[j][i];
	     }
	  }
          fwrite(Snapshot, sizeof(float), m*n, stream_snap);
	  flag_snap = flag_snap+1;
	}
    // =========================================

     for (i=0; i < numb_rec; i++){
          wf[k][i] = u_2[index_zr+ h_rec_pts_z*i][index_xr + h_rec_pts_x*i];
     }

     for ( i = 0; i < m; i++){
	for ( j = 0; j < n; j++){
	      u_0[i][j] = u_1[i][j];
	      u_1[i][j] = u_2[i][j];
	}
     }
 
     printf("%d, %e, %e\n", k, u_1[index_xr][index_zr], u_2[index_zs][index_xs]);
         
     flag = flag+1;
  } // end for k ( time loop ) 

  fclose(stream_snap);


   float *OneD_Tmp =(float *) calloc( m*n , sizeof(float));

   for( i = 0; i < m; i++){     
      for( k = 0; k < n; k++){      
         index2 = k + i*n;        
         OneD_Tmp[index2] = Arrival_Time[i][k];      
         // printf("%f\n", OneD_Tmp[index2]);  
     }
   }
   
   FILE *stream100 = fopen("FA_Times_true.bin","wb");   
   fwrite(OneD_Tmp, sizeof(float), n*m, stream100);   
   fclose(stream100);

   for( i = 0; i < m; i++){     
      for( k = 0; k < n; k++){      
         index2 = k + i*n;        
         OneD_Tmp[index2] = Arrival_Time_MaxAmpl[i][k];        
     }
   }

   FILE *stream101 = fopen("MaxAmp_Times_true.bin","wb");   
   fwrite(OneD_Tmp, sizeof(float), n*m, stream101);   
   fclose(stream101);

   delete [] OneD_Tmp;

   // q - number of time samples
   float *rec_du =(float *) calloc( numb_rec*q , sizeof(float));
   
   for(i=0; i < numb_rec; i++){   
       for(k=0; k < q; k++){
           index2 = k + i*q;
           rec_du[index2] = wf[k][i];
       }
   }

  fwrite(rec_du, sizeof(float), numb_rec*q, stream1);
  fclose(stream1);

   // for (int i = 0; i < N_frequency*N_D_col*N_D_row; i++) { // Check that the file is written correctly.
   //    U_real[i] = 1.0f;  // Fill the array with ones.
   // }

  fwrite(U_real, sizeof(float), N_frequency*N_D_col*N_D_row, stream2);
  fwrite(U_imag, sizeof(float), N_frequency*N_D_col*N_D_row, stream21);

  fclose(stream2);
  fclose(stream21);


  FILE *stream77 = fopen("Impuls.bin","wb");   
  fwrite(impuls, sizeof(float), q, stream77);   
  fclose(stream77);

  free(U_real); free(U_imag); free(Frequency);
  
  free(rec_du);
  free(vel);
  free(impuls);
  
  free(Snapshot);

  de_allocate(u_0,m);
  de_allocate(u_1,m);
  de_allocate(u_2,m);
  de_allocate(wf,q);

  return;

} // end run_wave_equation


void de_allocate( float **arr,int t) {
	for (int i = 0; i < t;  i++)
		 delete[] arr[i];                 // STEP 1: DELETE THE COLUMNS

	delete[] arr;                        // STEP 2: DELETE THE ROWS
	}

} // namespace Wave

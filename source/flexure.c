
void isostasy3(celltype **cells,meshtype *mesh,iproptype iprop,flexproptype flexprop,double *W0)
{


  int i,j,k;
  double qm,wf,dd;
  
  int nx = (*mesh).nx;
  int ny = (*mesh).ny;
  double dx = (*mesh).dx; 
  double L = (*mesh).L; 
  double Te = flexprop.Te;
  double rho_i = iprop.rho;
  double rho_r = flexprop.rho_r; 
  double rho_a = flexprop.rho_a;
  double grav = 9.82;
  double D = 1.0e11*pow(Te,3.0)/(12.0*(1.0-0.25*0.25));
  double alpha = pow(4.0*D/(rho_a*grav),0.25);
  double wfm = 0.0; 
 
#pragma omp parallel shared(cells,mesh,wfm,W0) private(i,j,k,qm,wf,dd) firstprivate(nx,ny,dx,L,alpha,rho_i,rho_r,D)
  {

  /*loop grid to find average load in columns*/
#pragma omp for schedule(static)
  for (j=0;j<nx;j++) {
    qm = 0.0;
    for (i=0;i<ny;i++) {
      qm += -rho_i*(cells[i][j].ice-cells[i][j].iniice)+rho_r*(cells[i][j].periglacial_erosion+cells[i][j].abrasion+cells[i][j].quarrying+cells[i][j].hillslope_erosion);
    }
    qm *= grav*dx/((double)ny);
    W0[j] = qm*pow(alpha,3.0)/(8.0*D);
  }

  /*loop 1D grid to sum contributions*/

#pragma omp for schedule(static) reduction(+:wfm)
  for (j=0;j<nx;j++) {
    wf = 0.0;
    for (k=0;k<nx;k++) {
      dd = fabs(cells[0][k].x-cells[0][j].x)/alpha;
      wf += W0[k]*exp(-dd)*(cos(dd)+sin(dd));
      dd = fabs(2.0*L - cells[0][k].x-cells[0][j].x)/alpha; /*mirror at right edge*/
      wf += W0[k]*exp(-dd)*(cos(dd)+sin(dd));
    }
    /*add to grid*/
    for (i=0;i<ny;i++) {
      cells[i][j].bed -= cells[i][j].isostasy;      
      cells[i][j].isostasy = wf;
      cells[i][j].bed += cells[i][j].isostasy;      
    }
    wfm += wf;
  }

  }/*pragma*/


/*save mean isostasy to mesh*/    
  (*mesh).mean_isostasy = wfm/((double)nx);

}


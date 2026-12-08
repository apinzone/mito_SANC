#include "subcell.hpp"
#include "mito.hpp"

void CSubcell::compute_J_ATP_D(void)
{
#pragma omp parallel for collapse(3)
  for (int k = 0; k < nz; ++k)
  {
    for (int j = 0; j < ny; ++j)
    {
      for (int i = 0; i < nx; ++i)
      {
        int id = i + j * nx + k * (nx * ny);

        int idl = (i == 0)      ? id : id - 1;
        int idr = (i == nx - 1) ? id : id + 1;
        int idu = (j == 0)      ? id : id - nx;
        int idd = (j == ny - 1) ? id : id + nx;
        int idi = (k == 0)      ? id : id - nx * ny;
        int ido = (k == nz - 1) ? id : id + nx * ny;
        
        J_ATP_D[id] = (ATP_cyto[idl] + ATP_cyto[idr] - 2 * ATP_cyto[id]) * mito.DATP / (mito.l_L * mito.l_L)
                    + (ATP_cyto[idu] + ATP_cyto[idd] + ATP_cyto[idi] + ATP_cyto[ido] - 4 * ATP_cyto[id]) * mito.DATP / (mito.l_T * mito.l_T);
      }
    }
  }
}

void CSubcell::compute_J_H2O2_D(void)
{
#pragma omp parallel for collapse(3)
  for (int k = 0; k < nz; ++k)
  {
    for (int j = 0; j < ny; ++j)
    {
      for (int i = 0; i < nx; ++i)
      {
        int id = i + j * nx + k * (nx * ny);

        int idl = (i == 0)      ? id : id - 1;
        int idr = (i == nx - 1) ? id : id + 1;
        int idu = (j == 0)      ? id : id - nx;
        int idd = (j == ny - 1) ? id : id + nx;
        int idi = (k == 0)      ? id : id - nx * ny;
        int ido = (k == nz - 1) ? id : id + nx * ny;

        J_H2O2_D[id] = (H2O2_cyto[idl] + H2O2_cyto[idr] - 2 * H2O2_cyto[id]) * mito.DH2O2 / (mito.l_L * mito.l_L)
                    + (H2O2_cyto[idu] + H2O2_cyto[idd] + H2O2_cyto[idi] + H2O2_cyto[ido] - 4 * H2O2_cyto[id]) * mito.DH2O2 / (mito.l_T * mito.l_T);
      }
    }
  }
}



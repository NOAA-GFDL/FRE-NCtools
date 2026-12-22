/***********************************************************************
 *                   GNU Lesser General Public License
 *
 * This file is part of the GFDL FRE NetCDF tools package (FRE-NCTools).
 *
 * FRE-NCtools is free software: you can redistribute it and/or modify it under
 * the terms of the GNU Lesser General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or (at
 * your option) any later version.
 *
 * FRE-NCtools is distributed in the hope that it will be useful, but WITHOUT
 * ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
 * FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
 * for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with FRE-NCTools.  If not, see
 * <http://www.gnu.org/licenses/>.
 **********************************************************************/
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <netcdf.h>
#include <math.h>
#include <time.h>
#include "globals_gpu.h"
#include "conserve_interp_gpu.h"
#include "interp_utils_gpu.h"
#include "create_xgrid_gpu.h"
#include "create_xgrid_utils_gpu.h"
#include "general_utils_gpu.h"
#include "mpp.h"
#include "mpp_io.h"
#include "read_mosaic.h"

/*******************************************************************************
  void setup_conserve_interp
  Setup the interpolation weight for conservative interpolation
*******************************************************************************/
void setup_conserve_interp_gpu(int ntiles_input_grid, Grid_config *input_grid, int ntiles_output_grid,
			   Grid_config *output_grid, Interp_config_gpu *interp_gpu, unsigned int opcode)
{

  if( opcode & READ) {
    read_remap_file_gpu(ntiles_input_grid, ntiles_output_grid, output_grid, input_grid, interp_gpu, opcode);
    copy_interp_to_device_gpu(ntiles_input_grid, ntiles_output_grid, interp_gpu, opcode);
    if(opcode & CHECK_CONSERVE) check_area_conservation(ntiles_output_grid, ntiles_input_grid, output_grid, interp_gpu);
    return;
  }

  for(int otile=0; otile<ntiles_output_grid; otile++) {

    int nlon_output_cells = output_grid[otile].nxc;
    int nlat_output_cells = output_grid[otile].nyc;
    int ncells_output_grid = nlon_output_cells*nlat_output_cells;
    int ngridpts_output_grid = (nlon_output_cells+1)*(nlat_output_cells+1);

    Grid_cells_struct_config output_grid_cells;

    interp_gpu[otile].nxcells = 0;

    copy_grid_to_device_gpu(ngridpts_output_grid, output_grid[otile].latc, output_grid[otile].lonc);

    get_grid_cell_struct_gpu( nlon_output_cells, nlat_output_cells, output_grid+otile, &output_grid_cells );

    for(int itile=0; itile<ntiles_input_grid; itile++){

      int nlon_input_cells = input_grid[itile].nx;
      int nlat_input_cells = input_grid[itile].ny;
      int ncells_input_grid = nlon_input_cells * nlat_input_cells;
      int ngridpts_input_grid = (nlon_input_cells+1)*(nlat_input_cells+1);
      int jlat_overlap_starts=0, jlat_overlap_ends=0, nxcells=0, upbound_nxcells=0;
      int *approx_nxcells_per_ij1=NULL, *ij2_start=NULL, *ij2_end=NULL;
      double *input_grid_mask=NULL;

      copy_grid_to_device_gpu(ngridpts_input_grid, input_grid[itile].latc, input_grid[itile].lonc);

      get_input_grid_mask_gpu(ncells_input_grid, &input_grid_mask);

      //get the input grid portion (bounding index) that overlaps with the output grid in the latitudonal direction.
      get_bounding_indices_gpu(nlon_output_cells, nlat_output_cells, nlon_input_cells, nlat_input_cells,
                               output_grid[otile].latc, input_grid[itile].latc, &jlat_overlap_starts, &jlat_overlap_ends);

      create_upbound_nxcells_arrays_on_device_gpu( ncells_input_grid, &approx_nxcells_per_ij1, &ij2_start, &ij2_end);

      upbound_nxcells = get_upbound_nxcells_2dx2d_gpu( nlon_input_cells, nlat_input_cells,
                                                       nlon_output_cells, nlat_output_cells,
                                                       jlat_overlap_starts, jlat_overlap_ends,
                                                       input_grid[itile].lonc, input_grid[itile].latc,
                                                       output_grid[otile].lonc, output_grid[otile].latc,
                                                       input_grid_mask,
                                                       &output_grid_cells,
                                                       approx_nxcells_per_ij1, ij2_start, ij2_end);

      if(opcode & GREAT_CIRCLE) {
        printf("GREAT_CIRCLE HAS NOT BEEN IMPLEMENTED YET\n");
        exit(0);
      }
      else {

        if(opcode & CONSERVE_ORDER1) {
          nxcells= create_xgrid_2dx2d_order1_gpu( nlon_input_cells, nlat_input_cells,
                                                  nlon_output_cells, nlat_output_cells,
                                                  jlat_overlap_starts, jlat_overlap_ends,
                                                  input_grid[itile].lonc, input_grid[itile].latc,
                                                  output_grid[otile].lonc, output_grid[otile].latc,
                                                  upbound_nxcells,
                                                  input_grid_mask,
                                                  &output_grid_cells,
                                                  approx_nxcells_per_ij1, ij2_start, ij2_end,
                                                  interp_gpu[otile].input_tile+itile);
          interp_gpu[otile].nxcells+=nxcells;
        }
        else if(opcode & CONSERVE_ORDER2) {
          nxcells= create_xgrid_2dx2d_order2_gpu( nlon_input_cells, nlat_input_cells,
                                                  nlon_output_cells, nlat_output_cells,
                                                  jlat_overlap_starts, jlat_overlap_ends,
                                                  input_grid[itile].lonc, input_grid[itile].latc,
                                                  output_grid[otile].lonc, output_grid[otile].latc,
                                                  upbound_nxcells,
                                                  input_grid_mask,
                                                  &output_grid_cells,
                                                  approx_nxcells_per_ij1, ij2_start, ij2_end,
                                                  interp_gpu[otile].input_tile+itile, input_grid[itile].cell_area);
          interp_gpu[otile].nxcells+=nxcells;
        }
        else mpp_error("conserve_interp: interp_method should be CONSERVE_ORDER1 or CONSERVE_ORDER2");
      } //conserve_order methods

      free_upbound_nxcells_arrays_gpu(ncells_input_grid, &approx_nxcells_per_ij1, &ij2_start, &ij2_end);
      free_input_grid_mask_gpu(ncells_input_grid, &input_grid_mask);
      delete_grid_from_device_gpu(ngridpts_input_grid, input_grid[itile].lonc, input_grid[itile].latc);

    } //input tile

    free_grid_cell_struct_gpu( ncells_output_grid, &output_grid_cells);
    delete_grid_from_device_gpu(ngridpts_output_grid, output_grid[otile].lonc, output_grid[otile].latc);

  }//output tile

  if( opcode & WRITE) write_remap_file(ntiles_output_grid, ntiles_input_grid, output_grid, input_grid, interp_gpu, opcode);
  if(opcode & CHECK_CONSERVE) check_area_conservation(ntiles_output_grid, ntiles_input_grid, output_grid, interp_gpu);

  if(mpp_pe() == mpp_root_pe())printf("NOTE: done calculating index and weight for conservative interpolation\n");

}; /* setup_conserve_interp */


/*******************************************************************************
 void read_remap_file
 Reads in the weight/remap file if provided and copies the data to the device
*******************************************************************************/
void read_remap_file_gpu(int ntiles_input_grid, int ntiles_output_grid,
                         Grid_config *output_grid, Grid_config *input_grid,
                         Interp_config_gpu *interp_gpu, unsigned int opcode)
{

  int *input_lon_index=NULL, *input_lat_index=NULL, *output_lon_index=NULL, *output_lat_index=NULL;
  double *xcell_area=NULL, *xcell_centroid_lon=NULL, *xcell_centroid_lat=NULL;
  int *input_tile_index=NULL, *itile_nxcells=NULL;

  for(int otile=0; otile<ntiles_output_grid; otile++) {
    if( interp_gpu[otile].file_exist ) {

      int fid, vid;
      int nlon_output_cells = output_grid[otile].nxc;
      int nxcells = read_mosaic_xgrid_size(interp_gpu[otile].remap_file);
      interp_gpu[otile].nxcells = nxcells;

      input_tile_index  = (int *)malloc(nxcells*sizeof(int));
      input_lon_index = (int *)malloc(nxcells*sizeof(int));
      input_lat_index = (int *)malloc(nxcells*sizeof(int));
      output_lat_index = (int *)malloc(nxcells*sizeof(int));
      output_lon_index = (int *)malloc(nxcells*sizeof(int));
      xcell_area = (double *)malloc(nxcells*sizeof(double));
      if( opcode & CONSERVE_ORDER2) {
        xcell_centroid_lon = (double *)malloc(nxcells*sizeof(double));
        xcell_centroid_lat = (double *)malloc(nxcells*sizeof(double));
      }

      if(opcode & CONSERVE_ORDER1)
        read_mosaic_xgrid_order1(interp_gpu[otile].remap_file, input_lon_index, input_lat_index,
                                 output_lon_index, output_lat_index, xcell_area);
      else
        read_mosaic_xgrid_order2(interp_gpu[otile].remap_file, input_lon_index, input_lat_index,
                                 output_lon_index, output_lat_index, xcell_area,
                                 xcell_centroid_lon, xcell_centroid_lat);

      //rescale the xgrid area
      for(int i=0; i<interp_gpu[otile].nxcells; i++) xcell_area[i] *= GAREA;

      //read in tile number of input parent cells
      fid = mpp_open(interp_gpu[otile].remap_file, MPP_READ);
      vid = mpp_get_varid(fid, "tile1");
      mpp_get_var_value(fid, vid, input_tile_index);
      mpp_close(fid);

      //tile number starts from 1, not 0, in the weight files
      for(int i=0 ; i<nxcells ; i++) input_tile_index[i]--;

      //get number of nxcells per input tile
      for(int itile=0 ; itile<ntiles_input_grid ; itile++) interp_gpu[otile].input_tile[itile].nxcells=0;
      for(int i=0 ; i<nxcells ; i++) interp_gpu[otile].input_tile[ input_tile_index[i] ].nxcells++;

      for(int itile=0 ; itile<ntiles_input_grid ; itile++) {
        int nxcells_gpu = interp_gpu[otile].input_tile[itile].nxcells;
        interp_gpu[otile].input_tile[itile].input_parent_cell_index  = (int *)malloc(nxcells_gpu*sizeof(int));
        interp_gpu[otile].input_tile[itile].output_parent_cell_index = (int *)malloc(nxcells_gpu*sizeof(int));
        interp_gpu[otile].input_tile[itile].xcell_area  = (double *)malloc(nxcells_gpu*sizeof(double));
        if(opcode & CONSERVE_ORDER2) {
          interp_gpu[otile].input_tile[itile].dcentroid_lon = (double *)malloc(nxcells_gpu*sizeof(double));
          interp_gpu[otile].input_tile[itile].dcentroid_lat = (double *)malloc(nxcells_gpu*sizeof(double));
        }
      }

      itile_nxcells = (int *)calloc(ntiles_input_grid, sizeof(int));
      for(int i=0 ; i<nxcells ; i++) {
        int itile = input_tile_index[i];
        int ii=itile_nxcells[itile];
        int nlon_input_cells = input_grid[itile].nxc;
        interp_gpu[otile].input_tile[itile].input_parent_cell_index[ii]
          = input_lat_index[i]*nlon_input_cells + input_lon_index[i];
        interp_gpu[otile].input_tile[itile].output_parent_cell_index[ii]
          = output_lat_index[i]*nlon_output_cells + output_lon_index[i];
        interp_gpu[otile].input_tile[itile].xcell_area[ii] = xcell_area[i];
        if( opcode & CONSERVE_ORDER2) {
          interp_gpu[otile].input_tile[itile].dcentroid_lon[ii] = xcell_centroid_lon[i];
          interp_gpu[otile].input_tile[itile].dcentroid_lat[ii] = xcell_centroid_lat[i];
        }
        itile_nxcells[itile]++;
      }

      free(input_tile_index); input_tile_index = NULL;
      free(itile_nxcells)   ; itile_nxcells = NULL;
      free(input_lon_index) ; input_lon_index = NULL;
      free(input_lat_index) ; input_lat_index = NULL;
      free(output_lon_index); output_lon_index = NULL;
      free(output_lat_index); output_lat_index = NULL;
      free(xcell_area); xcell_area = NULL;
      free(xcell_centroid_lon); xcell_centroid_lon = NULL;
      free(xcell_centroid_lat); xcell_centroid_lat = NULL;

    }//if file exists
  } //ntiles out

  printf("NOTE: Finish reading index and weight for conservative interpolation from file.\n");

} //end read_remap_file

/*******************************************************************************
 void write_remap_file
 write out the traditional remap file.
*******************************************************************************/
void write_remap_file(const int ntiles_output_grid, const int ntiles_input_grid, Grid_config *output_grid,
                      Grid_config *input_grid, Interp_config_gpu *interp_gpu, unsigned int opcode)
{

  //copy and pasted from the original code with start and write

  for(int otile=0 ; otile<ntiles_output_grid ; otile++) {

    Interp_config_gpu *p_interp_gpu = interp_gpu+otile;
    int nxcells=p_interp_gpu->nxcells;
    int nlon_input_cells, ii;

    size_t start[4] = {0,0,0,0}, nwrite[4] = {1, 1, 1, 1};
    int *data_int=NULL;
    double *data_double=NULL;

    int fid = mpp_open( interp_gpu[otile].remap_file, MPP_WRITE);
    int dim_string = mpp_def_dim(fid, "string", STRING);
    int dim_ncells = mpp_def_dim(fid, "ncells", nxcells);
    int dim_two    = mpp_def_dim(fid, "two", 2);
    int dims[4] = {dim_ncells, dim_two, 0, 0};

    int id_tile1 = mpp_def_var(fid, "tile1", NC_INT, 1, &dim_ncells, 1,
                               "standard_name", "tile_number_in_mosaic1");
    int id_tile1_cell = mpp_def_var(fid, "tile1_cell", NC_INT, 2, dims, 1,
                                    "standard_name", "parent_cell_indices_in_mosaic1");
    int id_tile2_cell = mpp_def_var(fid, "tile2_cell", NC_INT, 2, dims, 1,
                                    "standard_name", "parent_cell_indices_in_mosaic2");
    int id_xgrid_area = mpp_def_var(fid, "xgrid_area", NC_DOUBLE, 1, &dim_ncells, 2,
                                    "standard_name", "exchange_grid_area", "units", "m2");
    int id_tile1_dist = (opcode & CONSERVE_ORDER2) ?
      mpp_def_var(fid, "tile1_distance", NC_DOUBLE, 2, dims, 1,
                  "standard_name", "distance_from_parent1_cell_centroid") : 0 ;

    nwrite[0] = nxcells;
    mpp_end_def(fid);

    data_int = (int *)malloc(nxcells*sizeof(int));
    data_double = (double *)malloc(nxcells*sizeof(double));

    //update data on host
    for(int itile=0 ; itile<ntiles_input_grid ; itile++) {
      Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
      int itile_nxcells = p_interp_for_itile->nxcells;
#pragma acc update host( p_interp_for_itile->input_parent_cell_index[:itile_nxcells], \
                         p_interp_for_itile->output_parent_cell_index[:itile_nxcells], \
                         p_interp_for_itile->xcell_area[:itile_nxcells])
#pragma acc update if(opcode &CONSERVE_ORDER2) host(p_interp_for_itile->dcentroid_lon[:itile_nxcells], \
                                                    p_interp_for_itile->dcentroid_lat[:itile_nxcells])
    }

    //input tile
    ii = 0;
    for( int itile=0 ; itile<ntiles_input_grid ; itile++ ) {
      Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
      int itile_nxcells = p_interp_for_itile->nxcells;
      for( int i=0 ; i<itile_nxcells ; i++ ){
        data_int[ii] = itile+1;
        ii++;
      }
    }
    mpp_put_var_value(fid, id_tile1, data_int);

    // i (x, lon) indices of input parent
    ii=0;
    for( int itile=0 ; itile<ntiles_input_grid ; itile++){
      Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
      int itile_nxcells = p_interp_for_itile->nxcells;
      nlon_input_cells = input_grid[itile].nxc;
      for( int i=0 ; i<itile_nxcells; i++) {
        data_int[ii] = p_interp_for_itile->input_parent_cell_index[i]%nlon_input_cells+1;
        ii++;
      }
    }
    mpp_put_var_value_block(fid, id_tile1_cell, start, nwrite, data_int);

    // i (x, lon) indices of output parent
    ii=0;
    nlon_input_cells = output_grid[otile].nxc;
    for( int itile=0 ; itile<ntiles_input_grid ; itile++){
      Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
      int itile_nxcells = p_interp_for_itile->nxcells;
      for( int i=0 ; i<itile_nxcells; i++) {
        data_int[ii] = p_interp_for_itile->output_parent_cell_index[i]%nlon_input_cells+1;
        ii++;
      }
    }
    mpp_put_var_value_block(fid, id_tile2_cell, start, nwrite, data_int);

    start[1]=1;

    // j (y, lat) indices of input parent
    ii=0;
    for( int itile=0 ; itile<ntiles_input_grid ; itile++){
      Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
      int itile_nxcells = p_interp_for_itile->nxcells;
      nlon_input_cells = input_grid[itile].nxc;
      for( int i=0 ; i<itile_nxcells; i++) {
        data_int[ii] = p_interp_for_itile->input_parent_cell_index[i]/nlon_input_cells+1;
        ii++;
      }
    }
    mpp_put_var_value_block(fid, id_tile1_cell, start, nwrite, data_int);

    // j (y, lat) indices of output parent
    ii=0;
    nlon_input_cells = output_grid[otile].nxc;
    for( int itile=0 ; itile<ntiles_input_grid ; itile++){
      Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
      int itile_nxcells = p_interp_for_itile->nxcells;
      for( int i=0 ; i<itile_nxcells; i++) {
        data_int[ii] = p_interp_for_itile->output_parent_cell_index[i]/nlon_input_cells+1;
        ii++;
      }
    }
    mpp_put_var_value_block(fid, id_tile2_cell, start, nwrite, data_int);

    // exchange cell area
    ii=0;
    for( int itile=0 ; itile<ntiles_input_grid ; itile++){
      Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
      int itile_nxcells = p_interp_for_itile->nxcells;
      for( int i=0 ; i<itile_nxcells; i++) {
        data_double[ii] = p_interp_for_itile->xcell_area[i];
        ii++;
      }
    }
    mpp_put_var_value(fid, id_xgrid_area, data_double);

    if(opcode & CONSERVE_ORDER2) {
      ii=0; start[1] = 0 ;
      for( int itile=0 ; itile<ntiles_input_grid ; itile++) {
        Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
        int itile_nxcells = p_interp_for_itile->nxcells;
        for( int i=0 ; i<itile_nxcells ; i++) {
          data_double[ii] = p_interp_for_itile->dcentroid_lon[i];
          ii++;
        }
      }
      mpp_put_var_value_block(fid, id_tile1_dist, start, nwrite, data_double);

      ii=0; start[1] = 1 ;
      for( int itile=0 ; itile<ntiles_input_grid ; itile++) {
        Interp_per_input_tile *p_interp_for_itile = p_interp_gpu->input_tile+itile;
        int itile_nxcells = p_interp_for_itile->nxcells;
        for( int i=0 ; i<itile_nxcells ; i++) {
          data_double[ii] = p_interp_for_itile->dcentroid_lat[i];
          ii++;
        }
      }
      mpp_put_var_value_block(fid, id_tile1_dist, start, nwrite, data_double);
    }

    free(data_int)   ; data_int = NULL;
    free(data_double); data_double=NULL;

    mpp_close(fid);

  }//ntiles_out

}

void check_area_conservation(const int ntiles_output_grid, const int ntiles_input_grid, Grid_config *output_grid,
                             Interp_config_gpu *interp_gpu)
{

  for(int otile=0; otile<ntiles_output_grid; otile++) {

    int nlon_output_cells = output_grid[otile].nxc;
    int nlat_output_cells = output_grid[otile].nyc;
    int ncells = nlon_output_cells*nlat_output_cells;

    int max_ij=0;
    double max_ratio=0.0, ratio_change=0.0, max_area=0.0;
    double *recomputed_output_area = NULL; recomputed_output_area = (double *)calloc(ncells,sizeof(double));

#pragma acc enter data copyin(recomputed_output_area[:ncells])
    /* sum over exchange grid to get the area of output grid cells*/
    for(int itile=0; itile<ntiles_input_grid; itile++) {
      Interp_per_input_tile *m_interp = interp_gpu[otile].input_tile+itile;
      int nxcells = m_interp->nxcells;
      if(nxcells == 0) continue;
#pragma acc parallel loop present(m_interp[:1], m_interp->output_parent_cell_index[:nxcells], \
                                  m_interp->xcell_area[:nxcells], recomputed_output_area[:ncells])
      for(int i=0; i<nxcells; i++) {
        int ii = m_interp->output_parent_cell_index[i];
#pragma acc atomic update
        recomputed_output_area[ii] += m_interp->xcell_area[i];
      }
    }
#pragma acc exit data copyout(recomputed_output_area[:ncells])

    /* compare actual area and recomputed_output_area */
    for(int ij=0 ; ij<ncells ; ij++) {
      double actual_cell_area=output_grid[otile].cell_area[ij];
      ratio_change = fabs(actual_cell_area-recomputed_output_area[ij])/actual_cell_area;
      if(ratio_change > max_ratio) {
        max_ratio = ratio_change;
        max_area = recomputed_output_area[ij];
        max_ij = ij;
      }
      if( ratio_change > 1.e-4 ) {
        printf("(i,j)=(%d,%d), change = %g, area1=%g, recomputed_output_area=%g\n",
               ij%nlon_output_cells, ij/nlon_output_cells, ratio_change, output_grid[otile].cell_area[ij],recomputed_output_area[ij]);
      }
    }
    if(max_ratio == 0.0) max_area = recomputed_output_area[max_ij];
    printf("The maximum ratio change at (%d,%d) = %g, area1=%g, recomputed_output_area=%g\n",
           max_ij%nlon_output_cells, max_ij/nlon_output_cells, max_ratio, output_grid[otile].cell_area[max_ij], max_area);

    free(recomputed_output_area); recomputed_output_area = NULL;

  }//for each output tile

}

/*******************************************************************************
 void do_scalar_conserve_interp( )
 doing conservative interpolation
*******************************************************************************/
void do_scalar_conserve_interp_gpu(Interp_config_gpu *interp_gpu, int varid, int ntiles_input_grid, const Grid_config *input_grid,
                                   int ntiles_output_grid, const Grid_config *output_grid, const Field_config *field_in,
                                   Field_config *field_out, int nz, unsigned int opcode)
{
  int weights_exist = input_grid[0].weight_exist;;
  int cell_measures = field_in->var[varid].cell_measures;
  int cell_methods = field_in->var[varid].cell_methods;
  int target_grid = ( field_in->var[varid].use_volume ) ? 0 : (opcode & TARGET);
  int has_missing = field_in->var[varid].has_missing;
  double missing = (has_missing) ? field_in->var[varid].missing : -MAXVAL;
  double gsum_out=0.0;

  for(int level=0; level<nz; level++) for(int otile=0; otile<ntiles_output_grid; otile++) {

    int ncells_output_grid = output_grid[otile].nxc * output_grid[otile].nyc;
    double *p_fieldout_data = field_out[otile].data + (size_t)level*ncells_output_grid;
    int *out_miss    = NULL ; out_miss = (int *)malloc(ncells_output_grid*sizeof(int));
    double *out_area = NULL ; out_area = (double *)malloc(ncells_output_grid*sizeof(double));

#pragma acc enter data create(p_fieldout_data[:ncells_output_grid],    \
                              out_area[:ncells_output_grid],           \
                              out_miss[:ncells_output_grid])

#pragma acc parallel loop present(p_fieldout_data[:ncells_output_grid], \
                                  out_area[:ncells_output_grid],        \
                                  out_miss[:ncells_output_grid])
    for(int i=0; i<ncells_output_grid; i++) {
      p_fieldout_data[i] = 0.0;
      out_area[i] = 0.0;
      out_miss[i] = 0;
    }

    for(int itile=0 ; itile<ntiles_input_grid; itile++) {

      if(interp_gpu[otile].input_tile[itile].nxcells == 0) continue;
      int ncells_input_grid = input_grid[itile].nxc * input_grid[itile].nyc;
      int halo = (field_in->var[varid].interp_method == CONSERVE_ORDER2) ? 1 : 0;
      int data_size = (input_grid[itile].nx+2*halo)*(input_grid[itile].ny+2*halo);
      double *field_data = field_in[itile].data + (size_t)level*data_size;
      double *input_area_weight = NULL; input_area_weight = (double *)malloc(ncells_input_grid*sizeof(double));

      // this catches cases where theres a missing value and cell measure, so that the missing value
      // does not get interpretted as the actual area 
      if(has_missing && cell_measures && cell_methods != CELL_METHODS_SUM) {
        Interp_per_input_tile *minterp_gpu = interp_gpu[otile].input_tile+itile;
        int nxcells = minterp_gpu->nxcells;
        int nx = input_grid[itile].nxc;
        double *field_area = field_in[itile].area;
        double area_missing = field_in->var[varid].area_missing;
        int missing_area_count = 0;

        if(nxcells > 0) {
#pragma acc parallel loop present(minterp_gpu[:1], minterp_gpu->input_parent_cell_index[:nxcells]) \
                          copyin(field_data[:data_size], field_area[:ncells_input_grid]) \
                          reduction(+:missing_area_count)
          for(int ix=0; ix<nxcells; ix++) {
            int ij = minterp_gpu->input_parent_cell_index[ix];
            int data_index = halo ? (ij/nx+1)*(nx+2)+ij%nx+1 : ij;
            if(field_data[data_index] != missing && field_area[ij] == area_missing)
              missing_area_count++;
          }
        }
        if(missing_area_count) {
          fprintf(stderr, "name=%s, tile=%d\n", field_in->var[varid].name, itile);
          mpp_error("conserve_interp: data is not missing but area is missing");
        }
      }

#pragma acc enter data create(input_area_weight[:ncells_input_grid])
      get_input_area_weight(weights_exist, cell_measures, cell_methods, field_in+itile,
                            input_grid+itile, input_area_weight);

      if(opcode & CONSERVE_ORDER1)
        interp_data_order1(output_grid+otile, input_grid+itile, interp_gpu[otile].input_tile+itile,
                           input_area_weight, field_data, p_fieldout_data, out_area, out_miss, missing);
      if(opcode & CONSERVE_ORDER2)
        interp_data_order2(output_grid+otile, input_grid+itile, interp_gpu[otile].input_tile+itile,
                           input_area_weight, field_data, p_fieldout_data, out_area, out_miss,
                           field_in[itile].grad_mask + (size_t)level*ncells_input_grid,
                           field_in[itile].grad_y + (size_t)level*ncells_input_grid,
                           field_in[itile].grad_x + (size_t)level*ncells_input_grid, missing);

#pragma acc exit data delete(input_area_weight[:ncells_input_grid])
      free(input_area_weight) ; input_area_weight=NULL;

    } //itile

    if(opcode & CHECK_CONSERVE) {
      double tile_sum = 0.0;
#pragma acc parallel loop present(out_area[:ncells_output_grid],\
                                  p_fieldout_data[:ncells_output_grid])\
                          reduction(+:tile_sum)
      for(int i=0; i<ncells_output_grid; i++) {
        if(out_area[i] > 0) tile_sum += p_fieldout_data[i];
      }
      gsum_out += tile_sum;
    }

    if ( cell_methods == CELL_METHODS_SUM ) {
#pragma acc parallel loop present(out_area[:ncells_output_grid], \
                                  out_miss[:ncells_output_grid], \
                                  p_fieldout_data[:ncells_output_grid])
      for(int i=0; i<ncells_output_grid; i++) {
        if(out_area[i] == 0) {
          p_fieldout_data[i] = 0.0;
          if(out_miss[i] == 0) p_fieldout_data[i] = missing;
        }
      }
    }
    else {
#pragma acc parallel loop present(out_area[:ncells_output_grid], \
                                  out_miss[:ncells_output_grid], \
                                  p_fieldout_data[:ncells_output_grid])
      for(int i=0; i<ncells_output_grid; i++) {
        if(out_area[i] > 0) {
          p_fieldout_data[i] /= out_area[i];
        }
        else {
          p_fieldout_data[i] = 0.0;
          if(out_miss[i] == 0) p_fieldout_data[i] = missing;
        }
      }

      if( (target_grid) ) {
        double *p_gridout_area = output_grid[otile].cell_area;
#pragma acc parallel loop present(out_area[:ncells_output_grid])
        for(int i=0; i<ncells_output_grid; i++) out_area[i] = 0.0;

        for(int itile=0 ; itile<ntiles_input_grid; itile++) {
          Interp_per_input_tile *minterp_gpu = NULL ; minterp_gpu = interp_gpu[otile].input_tile+itile;
          int ixcells = minterp_gpu->nxcells;
          if(ixcells == 0) continue;

          if(cell_measures) {
            int ncells_input_grid = input_grid[itile].nxc * input_grid[itile].nyc;
            double *p_gridin_area = input_grid[itile].cell_area;
            double *p_fieldin_area = field_in[itile].area;
#pragma acc parallel loop present(minterp_gpu[:1], \
                                  minterp_gpu->output_parent_cell_index[:ixcells], \
                                  minterp_gpu->input_parent_cell_index[:ixcells], \
                                  minterp_gpu->xcell_area[:ixcells], \
                                  out_area[:ncells_output_grid]) \
                           copyin(p_fieldin_area[:ncells_input_grid], \
                                  p_gridin_area[:ncells_input_grid])
            for(int ix=0; ix<ixcells; ix++) {
              int ij2 = minterp_gpu->output_parent_cell_index[ix];
              int ij1 = minterp_gpu->input_parent_cell_index[ix];
              double area = minterp_gpu->xcell_area[ix];
#pragma acc atomic update
              out_area[ij2] += area*p_fieldin_area[ij1]/p_gridin_area[ij1];
            }
          }
          else {
#pragma acc parallel loop present(minterp_gpu[:1], \
                                  minterp_gpu->output_parent_cell_index[:ixcells], \
                                  minterp_gpu->xcell_area[:ixcells], \
                                  out_area[:ncells_output_grid])
            for(int ix=0; ix<ixcells; ix++) {
              int ij2 = minterp_gpu->output_parent_cell_index[ix];
#pragma acc atomic update
              out_area[ij2] += minterp_gpu->xcell_area[ix];
            }
          }
        }

#pragma acc parallel loop present(p_fieldout_data[:ncells_output_grid], out_area[:ncells_output_grid]) \
                          copyin(p_gridout_area[:ncells_output_grid])
        for(int i=0; i<ncells_output_grid; i++) {
          if(p_fieldout_data[i] != missing)
            p_fieldout_data[i] *= out_area[i]/p_gridout_area[i];
        }
      }
    }

#pragma acc exit data copyout(p_fieldout_data[:ncells_output_grid])
#pragma acc exit data delete(out_area[:ncells_output_grid],\
                             out_miss[:ncells_output_grid])

    free(out_area); out_area = NULL;
    free(out_miss); out_miss = NULL;
  } // level and otile

  /* conservation check if needed */
  if(opcode & CHECK_CONSERVE) {
    double gsum_in = 0.0;
    for(int itile=0; itile<ntiles_input_grid; itile++) {

      int nx1  = input_grid[itile].nx;
      int ny1  = input_grid[itile].ny;
      int halo = (field_in->var[varid].interp_method == CONSERVE_ORDER2) ? 1 : 0;
      for(int level=0; level<nz; level++) {
        const double *field_data = field_in[itile].data + (size_t)level*(nx1+2*halo)*(ny1+2*halo);
        for(int j=0; j<ny1; j++) for(int i=0; i<nx1; i++) {
          int ij = j*nx1+i;
          double dd = field_data[(j+halo)*(nx1+2*halo)+i+halo];
          if(dd != missing) {
            if(cell_measures) gsum_in += dd*field_in[itile].area[ij];
            else if(cell_methods == CELL_METHODS_SUM) gsum_in += dd;
            else gsum_in += dd*input_grid[itile].cell_area[ij];
          }
        }
      }
    }
    mpp_sum_double(1, &gsum_out);

    if(mpp_pe() == mpp_root_pe()) printf("the flux(data*area) sum of %s: input = %g, output = %g, diff = %g. \n",
                                         field_in->var[varid].name, gsum_in, gsum_out, gsum_out-gsum_in);

  }


}; /* do_scalar_conserve_interp_order */

void get_input_area_weight(const int weights_exist, const int cell_measures, const int cell_methods,
                           const Field_config *field_in, const Grid_config *input_grid,
                           double *input_area_weight)
{
  int ncells_input_grid = input_grid->nxc * input_grid->nyc;
  double *p_gridin_area  = NULL;
  double *p_fieldin_area = NULL;
  double *p_weight = NULL;

  p_gridin_area  = input_grid->cell_area;
  p_fieldin_area = field_in->area;
  p_weight = input_grid->weight;

  if(cell_methods == CELL_METHODS_SUM) {
#pragma acc parallel loop present(input_area_weight[:ncells_input_grid]) copyin(p_gridin_area[:ncells_input_grid])
    for(int i=0 ; i<ncells_input_grid ; i++) input_area_weight[i] = 1.0/p_gridin_area[i];
  }

  else if(cell_measures) {
#pragma acc parallel loop present(input_area_weight[:ncells_input_grid]) \
                          copyin(p_gridin_area[:ncells_input_grid],     \
                                 p_fieldin_area[:ncells_input_grid])
    for(int i=0 ; i<ncells_input_grid ; i++) input_area_weight[i] = p_fieldin_area[i]/p_gridin_area[i];
  }

  else {
#pragma acc parallel loop present(input_area_weight[:ncells_input_grid])
    for(int i=0 ; i<ncells_input_grid ; i++) input_area_weight[i]=1.0;
  }

  if(weights_exist){
#pragma acc parallel loop independent present(input_area_weight[:ncells_input_grid]) copyin(p_weight[:ncells_input_grid])
    for(int i=0; i<ncells_input_grid; i++) input_area_weight[i] *= p_weight[i];
  }

}

void interp_data_order1( const Grid_config *output_grid, const Grid_config *input_grid,
                         Interp_per_input_tile *minterp_gpu, double *input_area_weight, double *fieldin_data,
                         double *fieldout_data, double *out_area, int *out_miss, double missing)
{

  int nxcells = minterp_gpu->nxcells;
  int ncells_input_grid = input_grid->nxc * input_grid->nyc;
  int ncells_output_grid = output_grid->nxc * output_grid->nyc;

#pragma acc data present(minterp_gpu[:1],                                    \
                         minterp_gpu->input_parent_cell_index[:nxcells],   \
                         minterp_gpu->output_parent_cell_index[:nxcells],  \
                         minterp_gpu->xcell_area[:nxcells],                  \
                         input_area_weight[:ncells_input_grid],              \
                         fieldout_data[:ncells_output_grid],                 \
                         out_area[:ncells_output_grid],                      \
                         out_miss[:ncells_output_grid])                 \
  copyin(fieldin_data[:ncells_input_grid])
#pragma acc parallel loop
  for(int ix=0; ix<nxcells; ix++) {
    int ij1 = minterp_gpu->input_parent_cell_index[ix];
    int ij2 = minterp_gpu->output_parent_cell_index[ix];
    double area = minterp_gpu->xcell_area[ix];

    if( fieldin_data[ij1] == missing ) continue;

    area *= input_area_weight[ij1] ;
#pragma acc atomic update
    fieldout_data[ij2] += fieldin_data[ij1]*area ;
#pragma acc atomic update
    out_area[ij2] += area;
    out_miss[ij2] = 1;
  }

}

void interp_data_order2( const Grid_config *output_grid, const Grid_config *input_grid,
                         Interp_per_input_tile *minterp_gpu, double *input_area_weight, double *fieldin_data,
                         double *fieldout_data, double *out_area, int *out_miss,
                         int *grad_mask, double *grad_y, double *grad_x, double missing)
{

  int nxcells = minterp_gpu->nxcells;
  int n_halo_cells = 2;
  int input_nlon_cells = input_grid->nxc;
  int input_nlat_cells = input_grid->nyc;
  int input_data_ncells = (input_nlon_cells+n_halo_cells)*(input_nlat_cells+n_halo_cells);
  int ncells_input_grid = input_nlon_cells * input_nlat_cells;

  int output_nlon_cells = output_grid->nxc;
  int ncells_output_grid = output_nlon_cells * (output_grid->nyc);

#pragma acc data present( minterp_gpu[:1],                              \
                          minterp_gpu->input_parent_cell_index[:nxcells], \
                          minterp_gpu->output_parent_cell_index[:nxcells], \
                          minterp_gpu->xcell_area[:nxcells],            \
                          input_area_weight[:ncells_input_grid],        \
                          fieldout_data[:ncells_output_grid],           \
                          out_area[:ncells_output_grid],                \
                          out_miss[:ncells_output_grid])                \
  copyin(fieldin_data[:input_data_ncells],                              \
         grad_mask[:ncells_input_grid],                                 \
         grad_x[:ncells_input_grid], grad_y[:ncells_input_grid])
#pragma acc parallel loop
  for(int ix=0; ix<nxcells; ix++){
    int ij1 = minterp_gpu->input_parent_cell_index[ix];
    int ij2 = minterp_gpu->output_parent_cell_index[ix];
    double area = minterp_gpu->xcell_area[ix];
    double dx = minterp_gpu->dcentroid_lon[ix];
    double dy = minterp_gpu->dcentroid_lat[ix];

    int i1 = ij1%input_nlon_cells;
    int j1=ij1/input_nlon_cells;
    int data_pt = (j1+1)*(input_nlon_cells+n_halo_cells)+(i1+1);

    if( fieldin_data[data_pt] == missing ) continue;

    area *= input_area_weight[ij1] ;
#pragma acc atomic update
    fieldout_data[ij2] += (fieldin_data[data_pt] + (1-grad_mask[ij1])*
                           (grad_x[ij1]*dx + grad_y[ij1]*dy) )*area;
#pragma acc atomic update
    out_area[ij2] += area;
    out_miss[ij2] = 1;
  }

}

/*******************************************************************************
void get_bounding_indices
gets indices for latitude rows that overlap with ref_grid_lat
*******************************************************************************/
void get_bounding_indices_gpu(const int ref_nlon_cells, const int ref_nlat_cells,
                              const int nlon_cells, const int nlat_cells,
                              const double *ref_grid_lat, const double *grid_lat,
                              int *overlap_starts_here_index, int *overlap_ends_here_index)
{

  double ref_min_lat, ref_max_lat;
  int overlap_starts_here_index_tmp = nlat_cells; //declared to avoid dereferencing
  int overlap_ends_here_index_tmp = -1;

  int nlat_gridpts = nlat_cells+1;
  int nlon_gridpts = nlon_cells+1;

  ref_min_lat = minval_double_gpu((ref_nlat_cells+1)*(ref_nlon_cells+1), ref_grid_lat);
  ref_max_lat = maxval_double_gpu((ref_nlat_cells+1)*(ref_nlon_cells+1), ref_grid_lat);

#pragma acc parallel loop collapse(2) present(grid_lat[:nlat_gridpts]) \
                                      copyin(ref_min_lat, ref_max_lat) \
                                      copy(overlap_starts_here_index_tmp, overlap_ends_here_index_tmp)\
                                      reduction(min:overlap_starts_here_index_tmp) \
                                      reduction(max:overlap_ends_here_index_tmp)
  for(int jlat=0; jlat<nlat_gridpts; jlat++) {
    for(int ilon=0; ilon<nlon_gridpts; ilon++) {
      double lat = grid_lat[jlat*nlon_gridpts+ilon];
      if( lat > ref_min_lat ) overlap_starts_here_index_tmp = min(overlap_starts_here_index_tmp, jlat);
      if( lat < ref_max_lat ) overlap_ends_here_index_tmp   = max(overlap_ends_here_index_tmp, jlat);
    }
  }

  // top and bottom cells share grid points. -1 to get bottom cell; +1 to get top cells
  *overlap_starts_here_index = max(0, overlap_starts_here_index_tmp-1);
  *overlap_ends_here_index   = min(nlat_cells-1, overlap_ends_here_index_tmp+1);

}

void create_interp_gpu_itile_arrays_on_device_gpu(const int nxcells, const unsigned int opcode,
                                                  Interp_per_input_tile *interp_per_itile)
{

  interp_per_itile->input_parent_cell_index = (int *)malloc(nxcells *sizeof(int));
  interp_per_itile->output_parent_cell_index = (int *)malloc(nxcells *sizeof(int));
  interp_per_itile->xcell_area = (double *)malloc(nxcells * sizeof(double));

  if(opcode & CONSERVE_ORDER2) {
    interp_per_itile->dcentroid_lon = (double *)malloc(nxcells*sizeof(double));
    interp_per_itile->dcentroid_lat = (double *)malloc(nxcells*sizeof(double));
  }

#pragma acc enter data create(interp_per_itile)
#pragma acc enter data create(interp_per_itile->input_parent_cell_index[:nxcells], \
                              interp_per_itile->output_parent_cell_index[:nxcells], \
                              interp_per_itile->xcell_area[:nxcells])
  if(opcode & CONSERVE_ORDER2) {
#pragma acc enter data create(interp_per_itile->dcentroid_lon[:nxcells], \
                              interp_per_itile->dcentroid_lat[:nxcells])
  }

}

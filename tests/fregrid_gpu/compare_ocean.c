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
#include <math.h>
#include <netcdf.h>
#include <stdio.h>
#include <stdlib.h>

#define CHECK(call) do { \
    int status = (call); \
    if (status != NC_NOERR) { \
        fprintf(stderr, "%s: %s\n", #call, nc_strerror(status)); \
        return 1; \
    } \
} while (0)

int main(int argc, char **argv)
{
    const char *names[] = {"temp", "salt"};
    const size_t expected[] = {1, 2, 10, 72};
    int files[2];

    if (argc != 4) {
        fprintf(stderr, "Usage: %s cpu.nc gpu.nc require_missing\n", argv[0]);
        return 1;
    }
    CHECK(nc_open(argv[1], NC_NOWRITE, &files[0]));
    CHECK(nc_open(argv[2], NC_NOWRITE, &files[1]));

    for (int v = 0; v < 2; v++) {
        int varids[2], ndims, dimids[NC_MAX_VAR_DIMS];
        double missing[2], values[2][1 * 2 * 10 * 72];
        size_t valid_count = 0, missing_count = 0;

        for (int f = 0; f < 2; f++) {
            CHECK(nc_inq_varid(files[f], names[v], &varids[f]));
            CHECK(nc_inq_varndims(files[f], varids[f], &ndims));
            if (ndims != 4) {
                fprintf(stderr, "%s: unexpected rank %d\n", names[v], ndims);
                return 1;
            }
            CHECK(nc_inq_vardimid(files[f], varids[f], dimids));
            for (int d = 0; d < ndims; d++) {
                size_t len;
                CHECK(nc_inq_dimlen(files[f], dimids[d], &len));
                if (len != expected[d]) {
                    fprintf(stderr, "%s: unexpected length %zu in dimension %d\n",
                            names[v], len, d);
                    return 1;
                }
            }
            CHECK(nc_get_att_double(files[f], varids[f], "missing_value", &missing[f]));
            CHECK(nc_get_var_double(files[f], varids[f], values[f]));
        }
        for (size_t i = 0; i < sizeof(values[0]) / sizeof(values[0][0]); i++) {
            int cpu_missing = values[0][i] == missing[0];
            int gpu_missing = values[1][i] == missing[1];
            if (cpu_missing != gpu_missing) {
                fprintf(stderr, "%s[%zu]: CPU/GPU masks differ\n", names[v], i);
                return 1;
            }
            if (cpu_missing) {
                missing_count++;
            } else {
                double cpu = values[0][i], gpu = values[1][i];
                valid_count++;
                if (!isfinite(cpu) || !isfinite(gpu) ||
                    fabs(cpu - gpu) > 1e-8 + 1e-9 * fabs(cpu)) {
                    fprintf(stderr, "%s[%zu]: CPU %.17g, GPU %.17g\n",
                            names[v], i, cpu, gpu);
                    return 1;
                }
            }
        }
        if (!valid_count || (v == 1 && atoi(argv[3]) && !missing_count)) {
            fprintf(stderr, "%s: fixture lacks expected valid or missing values\n", names[v]);
            return 1;
        }
    }
    CHECK(nc_close(files[0]));
    CHECK(nc_close(files[1]));
    return 0;
}

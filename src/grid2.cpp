#ifndef GRID_2
#define GRID_2

#include "grid2.hpp"
#include <iostream>
#include <algorithm>
#include <omp.h>

Grid::Grid(int dim, double *gmin, double *gmax, double *gsize, int num_particles){

    // Grid Configuration

    dimension = dim;
    number_of_particles = num_particles;
    grid_size = new double[dimension];
    grid_min = new double[dimension];
    grid_max = new double[dimension];

    #pragma omp parallel for
    for(int i=0;i<dimension;i++){
        grid_size[i] = gsize[i];
        grid_min[i] = gmin[i];
        grid_max[i] = gmax[i];
    }

    grid_side = new double[dimension];
    
    #pragma omp parallel for
    for(int i=0;i<dimension;i++){
        grid_side[i] = grid_max[i] - grid_min[i];
    }

    ngrid = new int[dimension];
    
    #pragma omp parallel for
    for(int i=0;i<dimension;i++){
        ngrid[i] = int(grid_side[i]/grid_size[i]);
        if(!(ngrid[i] & 1)) ngrid[i] ++;
    }
        
    // Calculate number of grid cells

    grid = new int*[number_of_particles];
    for(int i=0;i<number_of_particles;i++){
        grid[i] = new int[dimension];
    }

    number_of_grid_cells = 1;
    for(int i=0;i<dimension;i++){
        number_of_grid_cells *= ngrid[i];
    }

    grid_start_at_particle = new int[number_of_grid_cells];
    grid_end_at_particle = new int[number_of_grid_cells];

    #pragma omp parallel for
    for(int i=0;i<number_of_grid_cells;i++){
        grid_start_at_particle[i] = -1;
        grid_end_at_particle[i] = -1;    
    }

    // Particle Information

    particle_grid = new int[number_of_particles];

    for(int i=0;i<number_of_particles;i++)
        particle_grid[i] = 0;

    particle_position_at_grid = new int[number_of_particles];

    for(int i = 0; i < number_of_particles; i++)
    particle_position_at_grid[i] = i;


};

Grid::~Grid(){
    delete[] grid_size;
    delete[] grid_side;
    delete[] grid_min;
    delete[] grid_max;
    delete[] ngrid;
    delete[] grid_start_at_particle;
    delete[] grid_end_at_particle;
    delete[] particle_grid;
    delete[] particle_position_at_grid;
    for(int i=0;i<number_of_particles;i++){
        delete[] grid[i];
    }
    delete[] grid;
};

int Grid::getGridIndex(int dim, double position){
    if (position >= grid_min[dim] && position <= grid_max[dim]){
        int igrid = int((position - grid_min[dim]) / grid_size[dim]);
        igrid = std::min(std::max(igrid, 0), ngrid[dim]-1);
        return igrid;

    } else {
        std::cout<<position<<" < "<<grid_min[dim]<<" or > "<<grid_max[dim]<<std::endl;
        std::cout<<"Particles Exceeded Grid Limit in dimension "<<dim<<std::endl;
        exit(1);
        return 0;
    }
};

void Grid::clearGrid(){
    #pragma omp parallel for
    for(int i=0;i<number_of_particles;i++){
        grid_start_at_particle[particle_grid[i]] = -1;
        grid_end_at_particle[particle_grid[i]] = -1;    
    }
};


void Grid::setGridatParticles(int particle_index, double *position){    
    int stride = 1;
    particle_grid[particle_index] = 0;
    for (int i = 0; i < dimension; ++i) {
        grid[particle_index][i] = getGridIndex(i, position[i]);
        particle_grid[particle_index] += grid[particle_index][i]*stride;
        stride *= ngrid[i];
    }
}

void Grid::setParticlesatGrid(){

    std::sort(particle_position_at_grid, particle_position_at_grid + number_of_particles,
          [&](int a, int b) {
              return particle_grid[a] < particle_grid[b];
          });

    grid_start_at_particle[particle_grid[particle_position_at_grid[0]]] = 0;
    grid_end_at_particle[particle_grid[particle_position_at_grid[number_of_particles-1]]] = number_of_particles-1;

    #pragma omp parallel for
    for (int i = 1; i < number_of_particles; i++) {
        if(particle_grid[particle_position_at_grid[i]] != particle_grid[particle_position_at_grid[i-1]]){
            grid_start_at_particle[particle_grid[particle_position_at_grid[i]]] = i;
            grid_end_at_particle[particle_grid[particle_position_at_grid[i-1]]] = i-1;    
        }
    }
};

#endif // GRID_2
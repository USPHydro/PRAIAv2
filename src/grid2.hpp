

class Grid{
public:
    // Grid Configuration

    int dimension;                      // number of dimensions
    double *grid_size;                  // grid size in each cell
    double *grid_min;                   // grid minimum value
    double *grid_max;                   // grid maximum value
    double *grid_side;                  // grid size in each dimension (max - min)
    int *ngrid;                         // number of grids in each dimension

    // Particle Information

    int number_of_particles;            // total number of particles
    int **grid;                         // grid indices for each particle for each dimension
    int *particle_grid;                 // grid index for each particle
    int *particle_position_at_grid;     // position of the particle in the grid cell

    // Grid Information

    int number_of_grid_cells;           // total number of grid cells
    int *grid_start_at_particle;        // starting particle index at each grid cell
    int *grid_end_at_particle;          // ending particle index at each grid cell    

    // Constructor and Destructor
    Grid(int dim, double *gmin, double *gmax, double *gsize, int num_particles);
    ~Grid();

    int getGridIndex(int dim, double position);
    int getGridIndex(int *indeces);
    void setGridatParticles(int particle_index, double *position);
    void setParticlesatGrid();
    void clearGrid();





};
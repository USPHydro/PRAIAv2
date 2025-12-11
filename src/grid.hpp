#ifndef GRID_
#define GRID_

#include "particle.hpp"
#include <vector>

class Grid{
    public:
    Grid *next;
    int index1, index2, index3, index;
    //std::vector<Particle*> particles; 
    std::vector<int> particles; 

    int start_part = -1, final_part = -1;
    
    Particle *part = nullptr;
    Grid();
};


#endif // GRID_
#ifndef PRINT_PROPAGATOR_HPP
#define PRINT_PROPAGATOR_HPP

#include "../graphChecker.hpp"
#include "../useful.h"

class PrintPropagator : public PartiallyDefinedGraphChecker
{
public:
    PrintPropagator(int frequency)
    {
        this->name = "PrintPropagator";
        this->frequency = frequency;
        this->onlyCheckFinal = false;
        this->checkFinal = false;
    }
    void checkProperty(const adjacency_matrix_t &matrix)
    {
        // print edge list in python format
        std::cout << "partially defined known present edges: [";
        bool first = true;
        for (size_t i = 0; i < matrix.size(); i++)
            for (size_t j = i + 1; j < matrix.size(); j++)
            {
                if (matrix[i][j] == truth_value_true)
                {
                    if (!first)
                        std::cout << ", ";
                    std::cout << "(" << i << ", " << j << ")";
                    first = false;
                }
            }
        std::cout << "]" << std::endl;
    }
};

#endif

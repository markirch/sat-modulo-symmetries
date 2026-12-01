// Minimaylity check for hypergraphs (only feasabile for 7 dimensions or less)

#include "../useful.h"

inline int flipBit(int x, int k)
{
    return x ^ (1 << k);
}

inline int getBit(int x, int k)
{
    return (x >> k) & 1;
}

inline void setBit(int &x, int k, int value)
{
    if (value)
        x |= (1 << k);
    else
        x &= ~(1 << k);
}

inline int getDifferentBit(int x, int y)
{
    // returns the index of the first bit that is different between x and y
    for (int i = 0; i < sizeof(int) * 8; i++)
    {
        if (getBit(x, i) != getBit(y, i))
            return i;
    }
    return -1; // no different bit found
}

// v is the vertex tried to be mapped to 0, and the permutation of the dimensions is given
void testPermutation(int v, const vector<int> &permutationOfDimensions, int k, const vector<vector<truth_value_t>> &incidenceMatrix, bool negated = false)
{
    // iterate over all edges in the lexicographic order and compare with permuted version
    for (int u = 0; u < (int)incidenceMatrix.size(); u++)
    {
        for (int i = 0; i < k; i++)
        {
            int u2 = flipBit(u, i);
            if (u2 <= u) // only consider upper triangular part
                continue;

            // flip bits where v is 1
            int flipped_u = u ^ v;
            int perm_flip_u = 0;
            for (int j = 0; j < k; j++)
            {
                setBit(perm_flip_u, j, getBit(flipped_u, permutationOfDimensions[j]));
            }

            // same for u2
            int flipped_u2 = u2 ^ v;
            int perm_flip_u2 = 0;
            for (int j = 0; j < k; j++)
            {
                setBit(perm_flip_u2, j , getBit(flipped_u2, permutationOfDimensions[j]));
            }

            // swap perm_flip_u and perm_flip_u2 if necessary
            if (perm_flip_u > perm_flip_u2)
                std::swap(perm_flip_u, perm_flip_u2);

            if (!negated)
                if (u == perm_flip_u && u2 == perm_flip_u2)
                    continue; // same edge, skip

            truth_value_t valOriginal = incidenceMatrix[u][i];
            truth_value_t valPermuted = incidenceMatrix[perm_flip_u][permutationOfDimensions[i]];

            if (negated)
            {
                if (valPermuted == truth_value_true)
                    valPermuted = truth_value_false;
                else if (valPermuted == truth_value_false)
                    valPermuted = truth_value_true;
            }

            // cases where I can learn a clause
            if ((valOriginal == truth_value_true && valPermuted != truth_value_true) ||
                (valOriginal != truth_value_false && valPermuted == truth_value_false))
            {
                // TODO learn clause // TODO be careful with negated
            }

            if (valOriginal == truth_value_true)
            {
                // TODO extend clause
                continue;
            }

            if (valPermuted == truth_value_false)
            {
                // TODO extend clause // TODO be careful with negated
                continue;
            }

            return; // permutation doesn't lead to a smaller thing so we can stop here
        }
    }
}

/**
 * @brief Check whether the hypergraph is lexicographically minimal otherwise throw forbidden substructure.
 *
 * @param k
 * @param incidenceMatrix
 */
void minCheckHypergraph(int k, const vector<vector<truth_value_t>> &incidenceMatrix)
{
    // check if first vertex is fully defined and get degree
    int degree = 0;
    for (int i = 0; i < k; i++)
    {
        if (incidenceMatrix[0][i] == truth_value_unknown)
            return; // not fully defined
        if (incidenceMatrix[0][i] == truth_value_true)
            degree++;
    }

    int numVertices = 1 << k;
    // guess for vertex
    for (int v = 0; v < numVertices; v++)
    {
        // check if vertex is fully defined
        bool isFullyDefined = true;

        vector<int> neighbors;
        vector<int> non_neighbors;

        for (int i = 0; i < k; i++)
        {
            if (incidenceMatrix[v][i] == truth_value_unknown)
            {
                isFullyDefined = false;
                break; // not fully defined
            }
            else if (incidenceMatrix[v][i] == truth_value_true)
                neighbors.push_back(i);
            else
                non_neighbors.push_back(i);
        }

        if (!isFullyDefined)
            continue; // not fully defined

        int degree_v = (int)neighbors.size();         // degree of the vertex
        int antidegree_v = (int)non_neighbors.size(); // antidegree of the vertex

        if (degree_v < degree || (antidegree_v < degree))
        {
            // TODO already can construct a clause for sure
        }

        if (degree_v == degree)
        {
            // consider all permutations of the neighbors and non neighbors
            do
            {
                do
                {
                    vector<int> permutationOfDimensions;
                    // insert non_neighbors first
                    for (int i = 0; i < non_neighbors.size(); i++)
                        permutationOfDimensions.push_back(non_neighbors[i]);
                    // insert neighbors
                    for (int i = 0; i < neighbors.size(); i++)
                        permutationOfDimensions.push_back(neighbors[i]);

                    testPermutation(v, permutationOfDimensions, k, incidenceMatrix);

                } while (std::next_permutation(non_neighbors.begin(), non_neighbors.end()));
            } while (std::next_permutation(neighbors.begin(), neighbors.end()));

            // TODO improvement; also kinda sort non_neighbors by their degree
        }

        if (antidegree_v == degree)
        {
            // consider all permutations of the neighbors and non neighbors
            do
            {
                do
                {
                    vector<int> permutationOfDimensions;
                    // insert neighbors
                    for (int i = 0; i < neighbors.size(); i++)
                        permutationOfDimensions.push_back(neighbors[i]);

                    // insert non_neighbors first
                    for (int i = 0; i < non_neighbors.size(); i++)
                        permutationOfDimensions.push_back(non_neighbors[i]);

                    // negated version
                    testPermutation(v, permutationOfDimensions, k, incidenceMatrix, true);

                } while (std::next_permutation(non_neighbors.begin(), non_neighbors.end()));
            } while (std::next_permutation(neighbors.begin(), neighbors.end()));

            // TODO improvement; also kinda sort non_neighbors by their degree
        }
    }
}
#include "options.hpp"
#include <memory>

int main(int argc, char const **argv)
{
    const clock_t start = clock();
    int result;
    try
    {
        po::variables_map vm;
        std::unique_ptr<GraphSolver> solver(parseOptions(argc, argv, vm));
        result = solver->sms_solve();
    }
    catch (const std::exception &error)
    {
        std::cerr << "smsg: " << error.what() << '\n';
        return 1;
    }
    printf("Total time: %f\n", double(clock() - start) / CLOCKS_PER_SEC);
    return result;
}

#include "driver.hpp"
#include "volume.hpp"
int main(int argc, char **argv) {
    return arc::run<arc::Volume>(argc, argv);
}

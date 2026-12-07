// ptolemy_main.cpp — main entry for the `ptolemy` binary.
//
// Reads from argv[1] or from stdin (legacy `./ptolemy < input.in`), parses,
// then runs each calculation in the deck in order (InputParser::runAll), each
// dispatched to Elastic / InelasticReaction / Transfer.

#include "InputParser.h"
#include "Reaction.h"

int main(int argc, char** argv) {
    InputParser parser;
    if (!parser.parseFromArgs(argc, argv)) return 1;
    return parser.runAll() ? 0 : 1;
}

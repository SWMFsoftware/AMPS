// Bounded FWE29 source runner. Each implementation owns its SI reference
// checks and writes its per-step ledger into the caller's fresh directory.
#include <exception>
#include <iostream>
#include <string>

int RunFwe29ExpansionCase(bool spatial, const std::string& out);
int RunFwe29L1X(const std::string& out);
int RunFwe29Supply(const std::string& out);
int RunFwe29P1(const std::string& out);

int main(int argc, char** argv) {
  if (argc != 3) {
    std::cerr << "usage: fwe29 {L1-P|L1-PI|L1-X|L1-S|P1} OUTPUT_DIRECTORY\n";
    return 2;
  }
  const std::string selection(argv[1]);
  try {
    if (selection == "L1-P") return RunFwe29ExpansionCase(false, argv[2]);
    if (selection == "L1-PI") return RunFwe29ExpansionCase(true, argv[2]);
    if (selection == "L1-X") return RunFwe29L1X(argv[2]);
    if (selection == "L1-S") return RunFwe29Supply(argv[2]);
    if (selection == "P1") return RunFwe29P1(argv[2]);
    std::cerr << "unknown FWE29 preparation: " << selection << '\n';
    return 2;
  }
  catch (const std::ios_base::failure& e) {
    std::cerr << "FWE29 artifact I/O: " << e.what() << '\n';
    return 2;
  }
  catch (const std::exception& e) {
    std::cerr << "FWE29 " << selection << ": " << e.what() << '\n';
    return 1;
  }
}

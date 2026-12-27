// tests/support/child_process.hpp
//
// Small helpers for tests that drive a PROGRAM of this library (amhd-run,
// amhd-inspect) as a child process and read the files it leaves: the test
// then sees exactly what a user of the program sees.  Header only; no state.
//
// Failure behaviour: nothing here throws.  A child that could not be started
// or did not exit normally has exit status -1; a file that cannot be read is
// the empty text.  The caller decides what that means for its rows.
#pragma once

#include <fcntl.h>
#include <signal.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace AMPS::MHD::TestSupport {

// The bytes of `path` ("" if it cannot be read).
inline std::string ReadFile(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  std::ostringstream text;
  text << in.rdbuf();
  return text.str();
}

// Writes `bytes` to `path`, replacing it.  True when every byte was written.
inline bool WriteFile(const std::string& path, const std::string& bytes) {
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  out << bytes;
  return static_cast<bool>(out.flush());
}

struct ChildOutcome {
  int exit_status = -1;  // -1: the child did not start or did not exit normally
  std::string messages;  // its standard output and standard error
};

// Runs `program` with `arguments` and waits for it; both output streams go to
// the file `log`, whose content is returned.
inline ChildOutcome RunProgram(const std::string& program, const std::vector<std::string>& arguments, const std::string& log) {
  ChildOutcome outcome;
  std::vector<char*> argv;
  argv.push_back(const_cast<char*>(program.c_str()));
  for (const std::string& a : arguments) argv.push_back(const_cast<char*>(a.c_str()));
  argv.push_back(nullptr);
  const pid_t child = ::fork();
  if (child == 0) {
    const int fd = ::open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0 || ::dup2(fd, 1) < 0 || ::dup2(fd, 2) < 0) ::_exit(127);
    ::execv(program.c_str(), argv.data());
    ::_exit(127);
  }
  int status = 0;
  if (child > 0 && ::waitpid(child, &status, 0) == child && WIFEXITED(status)) outcome.exit_status = WEXITSTATUS(status);
  outcome.messages = ReadFile(log);
  return outcome;
}

// Starts `program` with `arguments` and returns at once; both output streams
// go to the file `log`.  Returns the process id of the child, or -1 when it
// could not be started.  The caller ends it with StopProgram.
inline pid_t StartProgram(const std::string& program, const std::vector<std::string>& arguments, const std::string& log) {
  std::vector<char*> argv;
  argv.push_back(const_cast<char*>(program.c_str()));
  for (const std::string& a : arguments) argv.push_back(const_cast<char*>(a.c_str()));
  argv.push_back(nullptr);
  const pid_t child = ::fork();
  if (child == 0) {
    const int fd = ::open(log.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd < 0 || ::dup2(fd, 1) < 0 || ::dup2(fd, 2) < 0) ::_exit(127);
    ::execv(program.c_str(), argv.data());
    ::_exit(127);
  }
  return child;
}

// Kills a child started by StartProgram (SIGKILL: the process gets no chance
// to clean up, like a machine that stops) and waits for it.  True when the
// child was ended by that signal; false when it had already exited or could
// not be waited for.
inline bool StopProgram(pid_t child) {
  if (child <= 0) return false;
  ::kill(child, SIGKILL);
  int status = 0;
  if (::waitpid(child, &status, 0) != child) return false;
  return WIFSIGNALED(status) && WTERMSIG(status) == SIGKILL;
}

// The `key=value` lines of a manifest or of a resolved deck.  A line without
// `=` is ignored; of a repeated key the last value is kept.
inline std::map<std::string, std::string> KeyValues(const std::string& text) {
  std::map<std::string, std::string> entries;
  std::istringstream in(text);
  std::string line;
  while (std::getline(in, line)) {
    const std::size_t eq = line.find('=');
    if (eq != std::string::npos) entries[line.substr(0, eq)] = line.substr(eq + 1);
  }
  return entries;
}

// `text` with the value of the deck key `key` replaced by `value` (the line
// `key=...` must exist exactly once; otherwise "" is returned).
inline std::string WithDeckValue(const std::string& text, const std::string& key, const std::string& value) {
  std::istringstream in(text);
  std::string line, out;
  int found = 0;
  while (std::getline(in, line)) {
    if (line.compare(0, key.size() + 1, key + "=") == 0) {
      line = key + "=" + value;
      ++found;
    }
    out += line + "\n";
  }
  return found == 1 ? out : std::string();
}

}  // namespace AMPS::MHD::TestSupport

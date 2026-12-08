"""Instrument the private timing build without changing AMPS production sources."""
import argparse
from pathlib import Path
import shutil


def replace(path, edits):
    body = path.read_text()
    for old, new in edits:
        if body.count(old) != 1:
            raise ValueError(f"{path}: expected one occurrence of {old.splitlines()[0]}")
        body = body.replace(old, new, 1)
    path.write_text(body)


def timed(text, slot):
    return f"P4WorkspaceProfile::Measure(&P4WorkspaceProfile::Sample::{slot},[&]() {{\n{text}\n    }});"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("private_tree", type=Path)
    args = parser.parse_args()
    tree=args.private_tree.resolve()
    # Operate on configured disposable builds. The canonical header in the
    # source worktree is never edited by this script.
    if not (tree/"build/main").is_dir() or (tree/".git").exists():
        raise ValueError("expected a configured source export with build/main")
    directory=tree/"src/pic/ecsim"
    header=directory/"gc_center_halo.h"
    source=directory/"comoving_current.cpp"
    shutil.copyfile(Path(__file__).with_name("p4_workspace_instrument.h"),
                    directory/"p4_workspace_instrument.h")
    reverse_pack="""for (std::size_t i = 0; i < outgoing_centres_.size(); ++i)
        std::copy_n(slot(outgoing_centres_[i]), components, partial.data() + i * components);"""
    reverse_unpack="""for (std::size_t i = 0; i < incoming_owners_.size(); ++i) {
        auto* owner = slot(incoming_owners_[i]);
        for (int component = 0; component < components; ++component)
          owner[component] += owner_values[i * components + component];
      }"""
    forward_pack="""for (std::size_t i = 0; i < incoming_owners_.size(); ++i) {
      std::copy_n(slot(incoming_owners_[i]), components, owner_values.data() + i * components);
    }"""
    forward_unpack="""for (std::size_t i = 0; i < outgoing_centres_.size(); ++i) {
      std::copy_n(partial.data() + i * components, components, slot(outgoing_centres_[i]));
    }"""
    exchange="""MPI_Alltoallv(send.empty() ? &dummy_send : send.data(), send_layout.counts.data(),
                  send_layout.offsets.data(), datatype, recv.empty() ? &dummy_recv : recv.data(),
                  recv_layout.counts.data(), recv_layout.offsets.data(), datatype, communicator_);"""
    replace(header, [
        ('#include <vector>', '#include <vector>\n#include "p4_workspace_instrument.h"'),
        ('std::vector<double> partial_, owner_values_;',
         'std::vector<double,P4WorkspaceProfile::Allocator<double>> partial_, owner_values_;'),
        ('template<class T>\n  void Exchange(const std::vector<T>& send, const Layout& send_layout,\n'
         '                std::vector<T>& recv,',
         'template<class T,class Alloc>\n  void Exchange(const std::vector<T,Alloc>& send, const Layout& send_layout,\n'
         '                std::vector<T,Alloc>& recv,'),
        (reverse_pack, timed(reverse_pack,"pack")),
        (reverse_unpack, timed(reverse_unpack,"unpack")),
        (forward_pack, timed(forward_pack,"pack")),
        (forward_unpack, timed(forward_unpack,"unpack")),
        (exchange, 'P4WorkspaceProfile::Wire(send_layout.counts,recv_layout.counts,sizeof(T));\n    '
         +timed(exchange,"mpi")),
    ])
    replace(source, [
        ('int rebuild=!meshPlan', 'P4WorkspaceProfile::Prepare trace(ThisThread);\n  int rebuild=!meshPlan'),
        ('if (rebuild) {\n    meshPlan=', 'if (rebuild) {\n    P4WorkspaceProfile::NewPlan();\n    meshPlan='),
    ])
    # Refresh only the generated copies of edited canonical sources.
    for name in ("comoving_current.cpp","gc_center_halo.h","p4_workspace_instrument.h"):
        shutil.copy2(directory/name,tree/"build/pic/ecsim"/name)


if __name__ == "__main__":
    main()

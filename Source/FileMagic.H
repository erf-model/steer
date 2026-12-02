#ifndef STEER_FILE_MAGIC_H_
#define STEER_FILE_MAGIC_H_

#include <string>

namespace steer {

//! True if `word`, the first word of a state file, is `magic` ("steer-<kind>"),
//! the "gust-<kind>" written while the solver was called GUST (October to
//! December 2026) or the "ablsteady-<kind>" written before that, so older
//! checkpoints and histories still restart.
inline bool is_file_magic (const std::string& word, const std::string& magic)
{
    const std::string prefix = "steer-";
    if (word == magic) { return true; }
    if (magic.compare(0, prefix.size(), prefix) != 0) { return false; }
    const std::string kind = magic.substr(prefix.size());
    return word == "gust-" + kind || word == "ablsteady-" + kind;
}

} // namespace steer

#endif

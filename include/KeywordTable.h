#pragma once
// KeywordTable.h — the Fortran Ptolemy input-keyword tables (CONTRL, source.f
// ~9685-9900): FLTWRD, INTWRD, JWRDS, SWTWRD (+SWTNUM/SWTSET), KEYWRD and the
// ALIAI synonym pairs, with Fortran's lookup rules:
//   * a keyword is compared on its first 8 characters (CHARACTER*8), upper case;
//   * the value tables are searched first, then the control keywords, and only
//     then the synonyms (the synonym's internal word is looked up again).
//
// InputParser uses this to match keywords the way Fortran does and to report
// words that Fortran would reject ("MISSPELLED KEYWORD") or that PtolemyCpp
// does not implement, instead of dropping them silently.

#include <string>

enum class FortranKeywordKind { None, Float, Integer, J, Switch, Control };

namespace KeywordTable {

// Upper-case and truncate to 8 characters (Fortran CHARACTER*8 keyword).
std::string truncate8(const std::string& word);

// Fortran's name for an input word: truncate8, then, if the word is not in any
// value/control table but is a synonym, the synonym's internal word.
std::string canonical(const std::string& word);

// Which Fortran table a canonical keyword belongs to (None if not a keyword).
FortranKeywordKind kind(const std::string& canon);

// For a switch keyword: which switch it sets (SWTNUM) and to what (SWTSET).
bool switchSetting(const std::string& canon, int& number, int& value);

const char* kindName(FortranKeywordKind k);

}  // namespace KeywordTable

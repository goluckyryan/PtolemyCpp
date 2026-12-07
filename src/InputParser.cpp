// InputParser.cpp — InputParser implementation: parses Ptolemy .in files and
// applies them to the reaction's COMMON-derived structs.

#include "InputParser.h"
#include "KeywordTable.h"
#include "ptolemy_types.h"
#include "Reaction.h"
#include "Elastic.h"
#include "Inelastic.h"
#include "Transfer.h"
#include "DwbaInputExpander.h"

#include <fstream>
#include <memory>
#include <sstream>
#include <iostream>
#include <iterator>
#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>

// File-scope alias to the InputParser-owned scanner buffer. Was an
namespace { auto& inputBuffer = InputParser::buffer(); }

// ============================================================================
// Static utility helpers
// ============================================================================

std::string InputParser::toUpper(const std::string& s) {
    std::string r = s;
    for (char& c : r) c = (char)std::toupper((unsigned char)c);
    return r;
}

std::string InputParser::trim(const std::string& s) {
    size_t a = s.find_first_not_of(" \t\r\n");
    if (a == std::string::npos) return "";
    size_t b = s.find_last_not_of(" \t\r\n");
    return s.substr(a, b - a + 1);
}

// Split on whitespace and commas; strip comments after '!' or '$'.
std::vector<std::string> InputParser::tokenize(const std::string& s) {
    std::vector<std::string> rawToks;
    std::string line = s;
    // strip '!' comment
    size_t ci = line.find('!');
    if (ci != std::string::npos) line = line.substr(0, ci);
    // strip '$' comment (Ptolemy uses $ for inline comments)
    ci = line.find('$');
    if (ci != std::string::npos) line = line.substr(0, ci);
    std::istringstream ss(line);
    std::string t;
    while (ss >> t) {
        // split on commas: replace comma with space and re-split
        bool hasComma = false;
        for (char& c : t) if (c == ',') { c = ' '; hasComma = true; }
        if (hasComma) {
            std::istringstream ss2(t);
            std::string t2;
            while (ss2 >> t2) rawToks.push_back(t2);
        } else {
            rawToks.push_back(t);
        }
    }

    // Pattern: token[i] ends without '=', token[i+1] == "=", token[i+2] is a value.
    std::vector<std::string> toks;
    for (size_t i = 0; i < rawToks.size(); i++) {
        // Check if next token is bare "="
        if (i + 2 < rawToks.size() && rawToks[i+1] == "=") {
            // Merge: "KEY" + "=" + "VALUE" → "KEY=VALUE"
            toks.push_back(rawToks[i] + "=" + rawToks[i+2]);
            i += 2;
        } else if (i + 1 < rawToks.size() && rawToks[i+1].size() > 1 && rawToks[i+1][0] == '=' &&
                   rawToks[i].find('=') == std::string::npos) {
            // "KEY" + "=VALUE" → "KEY=VALUE"
            toks.push_back(rawToks[i] + rawToks[i+1]);
            i += 1;
        } else if (i + 1 < rawToks.size() && rawToks[i+1] == "=") {
            // "KEY" + "=" with no following value → bare "KEY="
            toks.push_back(rawToks[i] + "=");
            i += 1;
        } else {
            toks.push_back(rawToks[i]);
        }
    }
    return toks;
}

// Join toks[start..] into a single string separated by single spaces.
std::string InputParser::joinTokensFrom(const std::vector<std::string>& toks, size_t start) {
    std::string rest;
    for (size_t i = start; i < toks.size(); i++) {
        if (i > start) rest += " ";
        rest += toks[i];
    }
    return rest;
}

// Try to match "KEY=VALUE" in a single token (case-insensitive).
// Also accepts "KEY=" with empty value (trailing '=') — caller handles next-token fallback.
// Keys are compared the Fortran way (first 8 characters, synonyms resolved), so
// ASYMPTOPIA=/ASYMPTOP= and VR=/V= are the same keyword.
bool InputParser::matchKeyValue(const std::string& tok, const std::string& key, std::string& valStr) {
    size_t eq = tok.find('=');
    if (eq == std::string::npos || eq == 0) return false;
    if (KeywordTable::canonical(tok.substr(0, eq)) != KeywordTable::canonical(key)) return false;
    valStr = tok.substr(eq + 1);
    return !valStr.empty();  // bare "KEY=" needs next-token
}

bool InputParser::getDouble(const std::string& tok, const std::string& key, double& out) {
    std::string valStr;
    if (!matchKeyValue(tok, key, valStr)) return false;
    try { out = std::stod(valStr); return true; }
    catch (...) { return false; }
}

bool InputParser::getInt(const std::string& tok, const std::string& key, int& out) {
    std::string valStr;
    if (!matchKeyValue(tok, key, valStr)) return false;
    try { out = std::stoi(valStr); return true; }
    catch (...) { return false; }
}

// Check if tok is exactly "KEY=" (bare equals, value follows in next token)
bool InputParser::isBareKey(const std::string& tok, const std::string& key) {
    if (tok.size() < 2 || tok.back() != '=' || tok.find('=') != tok.size() - 1) return false;
    return KeywordTable::canonical(tok.substr(0, tok.size() - 1)) == KeywordTable::canonical(key);
}

// Parse half-integer spin, e.g. "3/2-" → twoJ=3 (parity discarded).
// Also handles "0+" "3/2" "7/2-" "1/2+" "0" etc.
bool InputParser::parseHalfInt(const std::string& tok, int& twoJ) {
    std::string s = tok;
    // strip trailing parity (consumed but discarded — no caller reads it)
    if (!s.empty() && (s.back() == '+' || s.back() == '-')) s.pop_back();
    // check for fraction
    size_t slash = s.find('/');
    if (slash != std::string::npos) {
        int num = std::stoi(s.substr(0, slash));
        int den = std::stoi(s.substr(slash + 1));
        if (den == 2) { twoJ = num; return true; }
        return false;
    }
    // integer: J = N, twoJ = 2*N
    try { twoJ = 2 * std::stoi(s); return true; }
    catch (...) { return false; }
}

// ============================================================================
// parse() — main entry point
// ============================================================================
bool InputParser::parse(const std::string& path) {
    std::ifstream f(path);
    if (!f.is_open()) {
        std::fprintf(stderr, "InputParser: cannot open '%s'\n", path.c_str());
        return false;
    }
    return parse(f);
}

bool InputParser::parse(std::istream& f) {
    section_   = Section::TOPLEVEL;
    inBlock_  = false;

    std::string line;
    int lineNo = 0;
    while (std::getline(f, line)) {
        ++lineNo;
        std::string tl = trim(line);
        if (tl.empty()) continue;
        // comment lines ($ and ! are Ptolemy comment chars; # also)
        if (tl[0] == '!' || tl[0] == '#' || tl[0] == '$') continue;

        lineNo_ = lineNo;
        if (!parseLine(tl)) {
            std::fprintf(stderr, "InputParser: error at line %d: %s\n", lineNo, tl.c_str());
            // non-fatal — keep going
        }
    }
    // A deck whose last calculation is not followed by a top-level ';' still
    // runs it once (Fortran would stop without computing it).
    if (calculationsSinceReset_ == 0) endCalculation();
    return true;
}

// ============================================================================
// Calculations. Fortran runs a calculation at each top-level ';' (one that does
// not close a block). Keyword values carry over to the next calculation;
// RESET restores the defaults. Each calculation is a snapshot of the parsed
// input at its ';', run in order by runAll().
// ============================================================================
//
// Only elastic calculations may follow one another without RESET. After a
// transfer/inelastic calculation, Fortran has cleared the channel definitions
// and a further calculation fails (or, for elastic, runs on leftover state);
// a transfer/inelastic calculation after an elastic one fails too. Such a
// calculation is recorded as needing RESET, and runAll() stops there like the
// binary does.
void InputParser::endCalculation() {
    if (d_.reactionLine.empty() && !d_.isElastic) return;   // nothing defined to compute
    const bool isDwba = !d_.isElastic;
    const bool needsReset = (lastKindSinceReset_ == CalcKind::Dwba) ||
                            (isDwba && lastKindSinceReset_ != CalcKind::None);
    calculations_.push_back({d_, lineNo_, needsReset});
    lastKindSinceReset_ = isDwba ? CalcKind::Dwba : CalcKind::Elastic;
    calculationsSinceReset_++;
}

bool InputParser::runAll() {
    bool allOk = true;
    for (const Calculation& calc : calculations_) {
        if (calc.needsReset) {
            std::printf("0**** ERROR DETECTED IN PREVIOUS STEP.\n");
            std::fprintf(stderr, "ptolemy: error: line %d: a transfer or inelastic calculation must be "
                         "separated from other calculations by RESET (Fortran Ptolemy fails here too); "
                         "stopping\n", calc.line);
            return false;
        }
        d_ = calc.input;
        auto reaction = std::make_unique<Reaction>();
        applyToCommons(*reaction);
        allOk = dispatchCalculation(*reaction) && allOk;
    }
    return allOk;
}

// ============================================================================
// hasDwbaKeyword() — true if the first non-blank, non-comment line is "DWBA".
// ============================================================================
bool InputParser::hasDwbaKeyword(const std::string& content) {
    std::istringstream probe(content);
    std::string line;
    while (std::getline(probe, line)) {
        std::string t = trim(line);
        if (t.empty()) continue;
        if (t[0] == '!' || t[0] == '#' || t[0] == '$') continue;
        return toUpper(t) == "DWBA";
    }
    return false;
}

// ============================================================================
// parseDwba() — expand a human-readable DWBA reaction description to a Ptolemy
// deck (via DwbaInputExpander) and parse it. A leading "DWBA" keyword line, if
// present, is stripped before expansion.
// ============================================================================
bool InputParser::parseDwba(const std::string& content) {
    std::fprintf(stderr, "ptolemy: DWBA input detected, expanding...\n");
    std::string deck = content;
    std::istringstream probe(content);
    std::string line;
    while (std::getline(probe, line)) {
        std::string t = trim(line);
        if (t.empty() || t[0] == '!' || t[0] == '#' || t[0] == '$') continue;
        if (toUpper(t) == "DWBA") {
            size_t p = content.find(line);
            if (p != std::string::npos)
                deck = content.substr(0, p) + content.substr(p + line.size());
        }
        break;
    }
    std::string expanded = DwbaExpander::expand(deck);
    if (!createInfilePath_.empty()) {
        std::ofstream out(createInfilePath_);
        if (!out.is_open()) {
            std::fprintf(stderr, "ptolemy: --create-infile: cannot open '%s' for writing\n",
                         createInfilePath_.c_str());
            return false;
        }
        out << expanded;
        std::fprintf(stderr, "ptolemy: expanded deck written to %s\n", createInfilePath_.c_str());
    }
    std::istringstream in(expanded);
    return parse(in);
}

// ============================================================================
// parseFromArgs() — CLI entry.
// Recognizes optional flags before the input file path:
//   --fixedLS  use physics-standard <L*S> spin-orbit coupling.
//   --dwba     force DWBA input mode (human-readable reaction description).
//   --help     print usage.
// If no input file given (only flags or nothing), reads from stdin.
//
// DWBA auto-detection:
//   * file argument — slurp and use content-based detection (handles leading
//     comments / "DWBA" keyword); native decks are parsed by parse(path).
//   * stdin — detection MUST NOT extract from std::cin: the legacy linkule
//     memory pool used by the elastic path is sensitive to heap/stream layout
//     and any pre-read shifts it into a failing state. std::cin.peek() inspects
//     the next byte without extracting. A DWBA reaction line starts with a
//     mass-number digit; native Ptolemy decks start with a keyword letter or
//     comment char. Leading digit => DWBA, else native (parse std::cin). For a
//     DWBA stdin stream with leading comments or the "DWBA" keyword, pass --dwba
//     or use a file argument.
//   * inline — if the first positional argument is not a readable file and the
//     positional tokens joined form a DWBA reaction line (looksLikeDwba), they
//     are run as inline DWBA content:
//       ptolemy "16O(d,p)17O" 0+ 0d5/2 5/2+ 0 10MeV/u AK
//     (the shell needs the quoted parentheses). Anything else still gives the
//     "cannot open" error plus a hint.
// ============================================================================
bool InputParser::parseFromArgs(int argc, char** argv) {
    bool forceDwba = false;
    int firstNonFlag = 1;
    while (firstNonFlag < argc) {
        const char* a = argv[firstNonFlag];
        if (std::strcmp(a, "--fixedLS") == 0 || std::strcmp(a, "--fixed-ls") == 0) {
            d_.cliFixedLS = true;
            ++firstNonFlag;
            continue;
        }
        if (std::strcmp(a, "--dwba") == 0 || std::strcmp(a, "--DWBA") == 0) {
            forceDwba = true;
            ++firstNonFlag;
            continue;
        }
        if (std::strncmp(a, "--create-infile=", 16) == 0) {
            createInfilePath_ = std::string(a + 16);
            ++firstNonFlag;
            continue;
        }
        if (std::strcmp(a, "--create-infile") == 0) {
            if (firstNonFlag + 1 >= argc) {
                std::fprintf(stderr, "ptolemy: --create-infile requires a path argument\n");
                return false;
            }
            createInfilePath_ = argv[firstNonFlag + 1];
            firstNonFlag += 2;
            continue;
        }
        if (std::strcmp(a, "--help") == 0 || std::strcmp(a, "-h") == 0) {
            std::fprintf(stderr,
                "Usage: %s [--fixedLS] [--dwba] [--create-infile path] [input_file | reaction line]\n"
                "  --fixedLS    use physics-standard <L*S> spin-orbit coupling\n"
                "               (default: Cleopatra-faithful sigma*L convention)\n"
                "  --dwba       force DWBA input mode (human-readable reaction\n"
                "               description); otherwise auto-detected.\n"
                "  --create-infile write the expanded Ptolemy deck to `path`\n"
                "               (DWBA input only; no effect on native decks).\n"
                "  -h, --help   print this usage summary and exit.\n"
                "  input        path to input deck, or an inline DWBA reaction\n"
                "               line, e.g. ptolemy \"16O(d,p)17O\" 0+ 0d5/2 5/2+ 0\n"
                "               10MeV/u AK (quote it for the shell). If omitted,\n"
                "               reads stdin. Accepts a native Ptolemy deck or a\n"
                "               DWBA reaction description.\n",
                argv[0]);
            return false;
        }
        break;  // first non-flag token → input file path
    }

    // ---- file argument (or inline DWBA reaction line) ----
    if (firstNonFlag < argc) {
        const char* srcName = argv[firstNonFlag];
        std::ifstream f(srcName);
        if (!f.is_open()) {
            // Not a readable file. If the positional tokens form a DWBA
            // reaction line, run them inline: ptolemy "16O(d,p)17O" 0+ ...
            std::string inlineContent = argv[firstNonFlag];
            for (int i = firstNonFlag + 1; i < argc; ++i)
                inlineContent += " " + std::string(argv[i]);
            if (DwbaExpander::looksLikeDwba(inlineContent)) {
                std::fprintf(stderr, "ptolemy: inline DWBA reaction on the command line\n");
                if (!parseDwba(inlineContent)) {
                    std::fprintf(stderr, "ptolemy: parse failed on inline DWBA reaction\n");
                    return false;
                }
                return true;
            }
            std::fprintf(stderr, "ptolemy: cannot open '%s'\n", srcName);
            std::fprintf(stderr,
                "               hint: to run a reaction directly, quote it, e.g.\n"
                "                     ptolemy \"16O(d,p)17O\" 0+ 0d5/2 5/2+ 0 10MeV/u AK\n");
            return false;
        }
        std::stringstream ss; ss << f.rdbuf();
        std::string content = ss.str();
        bool ok;
        if (forceDwba || DwbaExpander::looksLikeDwba(content) || hasDwbaKeyword(content)) {
            ok = parseDwba(content);
        } else {
            if (!createInfilePath_.empty())
                std::fprintf(stderr,
                    "ptolemy: note: --create-infile ignored (native Ptolemy deck, no DWBA expansion)\n");
            ok = parse(srcName);  // unchanged native path
        }
        if (!ok) { std::fprintf(stderr, "ptolemy: parse failed on '%s'\n", srcName); return false; }
        return true;
    }

    // ---- stdin ----
    bool isDwba = forceDwba;
    if (!forceDwba) {
        int c = std::cin.peek();   // inspect only; does not extract
        if (c != EOF && std::isdigit((unsigned char)c)) isDwba = true;
    }
    if (isDwba) {
        std::string content((std::istreambuf_iterator<char>(std::cin)),
                             std::istreambuf_iterator<char>());
        if (!parseDwba(content)) {
            std::fprintf(stderr, "ptolemy: parse failed on stdin\n");
            return false;
        }
        return true;
    }
    if (!createInfilePath_.empty())
        std::fprintf(stderr,
            "ptolemy: note: --create-infile ignored (native Ptolemy deck, no DWBA expansion)\n");
    if (!parse(std::cin)) {        // unchanged native path
        std::fprintf(stderr, "ptolemy: parse failed on stdin\n");
        return false;
    }
    return true;
}

// ============================================================================
// parseLine() — dispatch based on current section and keyword
// ============================================================================
bool InputParser::parseLine(const std::string& raw) {
    // Strip $ inline comments before processing
    std::string clean = raw;
    size_t dc = clean.find('$');
    if (dc != std::string::npos) clean = clean.substr(0, dc);
    clean = trim(clean);
    if (clean.empty()) return true;

    // Lines of numbers that belong to a preceding ALLOCATE/DATA/BETAP/BETAT.
    if (skipValueLines_) {
        auto vt = tokenize(clean);
        bool allValues = !vt.empty();
        for (const auto& t : vt) {
            char c = t[0];
            if (!(std::isdigit((unsigned char)c) || c == '.' || c == '-' || c == '+')) { allValues = false; break; }
        }
        if (allValues) return true;
        skipValueLines_ = false;
    }

    // Continuation of a skipped coupled-channels argument list.
    if (skipParenDepth_ > 0) {
        for (char c : clean) skipParenDepth_ += (c == '(') - (c == ')');
        if (skipParenDepth_ < 0) skipParenDepth_ = 0;
        return true;
    }

    std::string u = toUpper(clean);
    auto toks = tokenize(clean);
    if (toks.empty()) return true;

    std::string kw = toUpper(toks[0]);
    // Fortran's name for the first word (8-char truncation + synonyms), so
    // e.g. PROJECTILE/PROJECTI/PROJEKTI and REACTION/REAKTION are the same.
    std::string kc = KeywordTable::canonical(kw);

    // ---- RESET ----
    if (kc == "RESET") {
        d_ = ParsedInput{};
        calculationsSinceReset_ = 0;
        lastKindSinceReset_ = CalcKind::None;
        section_ = Section::TOPLEVEL;
        inBlock_ = false;
        return true;
    }

    // ---- FIXEDLS (input-deck switch) ----
    // Bare keyword that selects the physics-standard <L*S> spin-orbit coupling
    // for this run, same effect as the --fixedLS CLI flag. See README
    // "Spin-orbit convention" for the relationship between input Vso under
    // the two modes. May appear anywhere at top level.
    if (kw == "FIXEDLS" || kw == "FIXED-LS") {
        d_.cliFixedLS = true;
        return true;
    }

    // ---- END / RETURN / QUIT / STOP ----
    if (kc == "RETURN") {
        return true;
    }

    // ---- PRINT level ----
    if (kc == "PRINT" && toks[0].find('=') == std::string::npos) {
        if (toks.size() > 1) {
            try { d_.printLevel = std::stoi(toks[1]); } catch (...) {}
        } else {
            d_.printLevel = 1;
        }
        return true;
    }

    // ---- CHANNEL: keyword (elastic scattering format) ----
    // Format: "CHANNEL: A + 208PB" or "CHANNEL: P + 208PB"
    if (kw == "CHANNEL:" || kc == "CHANNEL") {
        // Parse "projectile + target" from the rest
        // toks after CHANNEL: keyword are like: ["A", "+", "208PB"]
        // or after stripping colon from first tok
        std::string rest;
        size_t cPos = raw.find(':');
        if (cPos != std::string::npos)
            rest = trim(raw.substr(cPos + 1));
        else
            rest = joinTokensFrom(toks, 1);
        // Strip $ from rest too
        size_t dPos = rest.find('$');
        if (dPos != std::string::npos) rest = rest.substr(0, dPos);
        rest = trim(rest);
        // Parse "PROJ + TARGET" (+ is separator)
        // Use whitespace tokenization
        auto rtoks = tokenize(rest);
        // Remove "+" tokens
        std::vector<std::string> parts;
        for (auto& t : rtoks) if (t != "+") parts.push_back(t);
        if (parts.size() >= 1) d_.channelProjectile = toUpper(parts[0]);
        if (parts.size() >= 2) d_.channelTarget       = toUpper(parts[1]);
        // After CHANNEL keyword, top-level OM params belong to INCOMING
        openBlock(Section::INCOMING);
        d_.isElastic = true;
        return true;
    }

    // ---- ELASTIC SCATTERING keyword ----
    if (u == "ELASTIC SCATTERING" || kc == "ELASTIC") {
        d_.isElastic = true;
        // End of OM params block for elastic
        inBlock_ = false;
        section_  = Section::TOPLEVEL;
        if (u == "ELASTIC SCATTERING" || toks.size() == 1) return true;
        return parseTokens(joinTokensFrom(toks, 1));
    }

    // ---- Block headers ----
    // A header may be followed by keywords on the same line.
    {
        Section blk = Section::TOPLEVEL;
        if (kc == "PROJECTI") blk = Section::PROJECTILE;
        else if (kc == "TARGET") blk = Section::TARGET;
        else if (kc == "INCOMING") blk = Section::INCOMING;
        else if (kc == "OUTGOING") blk = Section::OUTGOING;
        if (blk != Section::TOPLEVEL) {
            openBlock(blk);
            if (toks.size() == 1) return true;
            return parseTokens(joinTokensFrom(toks, 1));
        }
    }

    // ---- REACTION: line ----
    if (kw == "REACTION:" || kc == "REACTION") {
        // rest of line after the keyword
        size_t pos = raw.find(':');
        std::string rest;
        if (pos != std::string::npos)
            rest = trim(raw.substr(pos + 1));
        else if (toks.size() > 1)
            // rebuild rest from toks[1..]
            rest = joinTokensFrom(toks, 1);
        // Strip $ comments from reaction line
        size_t dPos = rest.find('$');
        if (dPos != std::string::npos) rest = rest.substr(0, dPos);
        return parseReactionLine(trim(rest));
    }

    // ---- PARAMETERSET ----
    if (kc == "PARAMETE") {
        // rest of line
        std::string rest = joinTokensFrom(toks, 1);
        return parseParametersetLine(rest);
    }

    // ---- header: / TITLE: ignored (free text) ----
    if (kw == "HEADER:" || kc == "HEADER") return true;

    // ---- everything else: keyword tokens, block-aware ----
    return parseTokens(clean);
}

// ============================================================================
// parseReactionLine() — parse "48CA(D,P)49CA(3/2- 0.000) ELAB=30"
// Also handles "ELAB= 14.780" (space after '=')
// ============================================================================
bool InputParser::parseReactionLine(const std::string& rest) {
    // Store the full reaction string for REACTN
    d_.reactionLine = rest;
    d_.isElastic = false;   // a REACTION line defines a transfer/inelastic calculation

    // Parse eLab=X from the token list
    // Handle both "ELAB=30" and "ELAB= 14.780" (split token) forms
    auto toks = tokenize(rest);
    for (size_t i = 0; i < toks.size(); i++) {
        double v;
        if (getDouble(toks[i], "ELAB", v)) { d_.eLab = v; continue; }
        if (getDouble(toks[i], "ECM",  v)) { d_.eCm  = v; continue; }
        // Handle bare "ELAB=" followed by value in next token
        if (isBareKey(toks[i], "ELAB") && i + 1 < toks.size()) {
            try { d_.eLab = std::stod(toks[i+1]); i++; } catch (...) {}
            continue;
        }
        if (isBareKey(toks[i], "ECM") && i + 1 < toks.size()) {
            try { d_.eCm  = std::stod(toks[i+1]); i++; } catch (...) {}
            continue;
        }
    }

    // Parse the reaction notation: A(a,b)B(jProj Ex)
    // Find the main parentheses structure
    std::string s = trim(rest);
    // Strip eLab=... from the string for nucleus parsing
    size_t ePos = toUpper(s).find("ELAB=");
    if (ePos != std::string::npos) s = trim(s.substr(0, ePos));

    // validate the structural format so callers get a true/false parse result.
    size_t p1 = s.find('(');
    if (p1 == std::string::npos) return false;
    size_t p2 = s.find(')', p1);
    if (p2 == std::string::npos) return false;
    std::string ab = s.substr(p1 + 1, p2 - p1 - 1);
    return ab.find(',') != std::string::npos;
}

// ============================================================================
// parseParametersetLine() — "dpsb [r0target] [key=val ...]"
// The set name, then any keywords (handled like any other line).
// ============================================================================
bool InputParser::parseParametersetLine(const std::string& rest) {
    auto toks = tokenize(rest);
    if (toks.empty()) return false;
    d_.parameterSet = toUpper(toks[0]);
    // Keywords after the set name come after PARAMETERSET, so they override it.
    d_.paramsetSeen = true;
    if (toks.size() == 1) return true;
    return parseTokens(joinTokensFrom(toks, 1));
}

// ============================================================================
// tryBsToken() — one token in a bound-state block (PROJECTILE / TARGET)
// ============================================================================
bool InputParser::tryBsToken(const std::vector<std::string>& toks, size_t& i, ParsedInput::BSParams& bs) {
    {
        const std::string& tok = toks[i];
        std::string u = toUpper(tok);
        double dv; int iv;

        // wavefunction <type>
        if (u == "WAVEFUNCTION" || u == "WAVEFUNC" || u == "WAVEF") {
            // next token is the wf type
            if (i + 1 < toks.size()) { bs.wavefunction = toUpper(toks[++i]); }
            return true;
        }
        if (u == "AV18" || u == "RCWFN") {
            bs.wavefunction = u; return true;
        }

        if (getDouble(tok, "V",    dv)) { bs.V    = dv; bs.hasV    = true; return true; }
        if (getDouble(tok, "R0",   dv)) { bs.r0   = dv; bs.hasR0   = true; return true; }
        // Backward compat: Fortran syntax uses "R = value" (radius in fm)
        if (getDouble(tok, "R",    dv)) { bs.r    = dv; bs.hasR    = true; return true; }
        // Backward compat: Fortran PROJECTILE section uses "A = value" for diffuseness
        if (getDouble(tok, "A",    dv)) { bs.a    = dv; bs.hasA    = true; return true; }
        // Fortran syntax "Rc= value": absolute Coulomb radius in fm (not RC0)
        if (getDouble(tok, "RC",   dv)) { bs.rC   = dv; bs.hasRC   = true; return true; }
        if (getDouble(tok, "VSO",  dv)) { bs.vSo  = dv; bs.hasVSO  = true; return true; }
        if (getDouble(tok, "RSO0", dv)) { bs.rSo0 = dv; bs.hasRSO0 = true; return true; }
        if (getDouble(tok, "RSO",  dv)) { bs.rSo  = dv; bs.hasRSO  = true; return true; }
        if (getDouble(tok, "ASO",  dv)) { bs.aSo  = dv; bs.hasASO  = true; return true; }
        if (getDouble(tok, "RC0",  dv)) { bs.rC0  = dv; bs.hasRC0  = true; return true; }
        if (getDouble(tok, "E",    dv)) { bs.E    = dv; bs.hasE    = true; return true; }

        {
            bool got = false;
            for (int k = 0; k < 5 && !got; k++) {
                std::string key = "PARAM" + std::to_string(k + 1);
                if (getDouble(tok, key, dv)) { bs.param[k] = dv; bs.hasParam[k] = true; got = true; }
                else if (isBareKey(tok, key) && i + 1 < toks.size()) {
                    try { bs.param[k] = std::stod(toks[i+1]); bs.hasParam[k] = true; i++; got = true; } catch (...) {}
                }
            }
            if (got) return true;
        }
        // SPFACP / SPFACT are global keywords in Fortran: valid inside a
        // PROJECTILE/TARGET block too (SOLARIS puts spfacp= on the phiffer line).
        if (getDouble(tok, "SPFACP", dv)) { d_.spFactorProj = dv; return true; }
        if (getDouble(tok, "SPFACT", dv)) { d_.spFactor     = dv; return true; }
        if (getInt(tok, "L",     iv)) { bs.l     = iv; bs.hasL = true; return true; }
        if (getInt(tok, "NODES", iv)) { bs.nodes = iv; return true; }

        // Handle bare "KEY=" followed by value in next token
        auto tryBareDouble = [&](const std::string& key, double& destination, bool& flag) -> bool {
            if (isBareKey(tok, key) && i + 1 < toks.size()) {
                try { destination = std::stod(toks[i+1]); flag = true; i++; return true; } catch (...) {}
            }
            return false;
        };
        auto tryBareInteger = [&](const std::string& key, int& destination) -> bool {
            if (isBareKey(tok, key) && i + 1 < toks.size()) {
                try { destination = std::stoi(toks[i+1]); i++; return true; } catch (...) {}
            }
            return false;
        };
        if (tryBareDouble("V",    bs.V,    bs.hasV))    return true;
        if (tryBareDouble("R0",   bs.r0,   bs.hasR0))   return true;
        // Backward compat: Fortran syntax uses "R= value" (radius in fm)
        if (tryBareDouble("R",    bs.r,    bs.hasR))    return true;
        if (tryBareDouble("A",    bs.a,    bs.hasA))    return true;
        if (tryBareDouble("VSO",  bs.vSo,  bs.hasVSO))  return true;
        if (tryBareDouble("RSO0", bs.rSo0, bs.hasRSO0)) return true;
        if (tryBareDouble("RSO",  bs.rSo,  bs.hasRSO))  return true;
        if (tryBareDouble("ASO",  bs.aSo,  bs.hasASO))  return true;
        if (tryBareDouble("RC0",  bs.rC0,  bs.hasRC0))  return true;
        // Fortran syntax "Rc= value": absolute Coulomb radius in fm (not RC0)
        if (tryBareDouble("RC",   bs.rC,   bs.hasRC))   return true;
        if (tryBareDouble("E",    bs.E,    bs.hasE))    return true;
        if (tryBareInteger("L",     bs.l))      { bs.hasL = true; return true; }
        // Backward compat: Fortran syntax uses "NODES= value" (also "NODES = value")
        if (tryBareInteger("NODES", bs.nodes))  return true;
        if (tryBareInteger("N",     bs.nodes))  return true;  // Fortran also accepts bare N

        // jp=3/2 or jp=7/2-  (half-integer J); JP= and J= share the same body
        // JP= is the j of the bound nucleon; J= is the total J of the
        // composite nucleus (Fortran JWRDS 'JP' vs 'J'). They are different
        // quantities and must not share a field: they coincide only when the
        // core has spin 0.
        auto parseBsJ = [&](const std::string& jStr, double& dest) {
            int twoJ = 0;
            if (!jStr.empty()) {
                if (parseHalfInt(jStr, twoJ)) dest = twoJ / 2.0;
            } else if (i + 1 < toks.size()) {
                if (parseHalfInt(toUpper(toks[++i]), twoJ)) dest = twoJ / 2.0;
            }
        };
        if (u.rfind("JP=", 0) == 0) { parseBsJ(u.substr(3), bs.j);      return true; }
        if (u.rfind("J=",  0) == 0) { parseBsJ(u.substr(2), bs.jTotal); return true; }

        // JBIGA=1/2+ (spin of the target nucleus, inside the TARGET block)
        if (u.rfind("JBIGA=", 0) == 0) {
            std::string jStr = u.substr(6);
            int twoJ = 0;
            if (!jStr.empty()) {
                if (parseHalfInt(jStr, twoJ)) {
                    d_.jBigA = twoJ;
                }
            } else if (i + 1 < toks.size()) {
                if (parseHalfInt(toUpper(toks[++i]), twoJ)) {
                    d_.jBigA = twoJ;
                }
            }
            return true;
        }
    }
    return false;
}

// ============================================================================
// tryOmToken() — one token in an optical-model block (INCOMING / OUTGOING)
// Handles both "KEY=VALUE" and "KEY= VALUE" (bare-key + next-token) forms.
// ============================================================================
bool InputParser::tryOmToken(const std::vector<std::string>& toks, size_t& i, ParsedInput::OMParams& om) {
    {
        const std::string& tok = toks[i];
        double dv;
        if (getDouble(tok, "V",    dv)) { om.V    = dv; om.hasV    = true; return true; }
        if (getDouble(tok, "R0",   dv)) { om.r0   = dv; om.hasR0   = true; return true; }
        if (getDouble(tok, "A",    dv)) { om.a    = dv; om.hasA    = true; return true; }
        if (getDouble(tok, "VI",   dv)) { om.vI   = dv; om.hasVI   = true; return true; }
        if (getDouble(tok, "RI0",  dv)) { om.rI0  = dv; om.hasRI0  = true; return true; }
        if (getDouble(tok, "AI",   dv)) { om.aI   = dv; om.hasAI   = true; return true; }
        if (getDouble(tok, "VSI",  dv)) { om.vSi  = dv; om.hasVSI  = true; return true; }
        if (getDouble(tok, "rSi0", dv)) { om.rSi0 = dv; om.hasRSI0 = true; return true; }
        if (getDouble(tok, "ASI",  dv)) { om.aSi  = dv; om.hasASI  = true; return true; }
        if (getDouble(tok, "VSO",  dv)) { om.vSo  = dv; om.hasVSO  = true; return true; }
        if (getDouble(tok, "RSO0", dv)) { om.rSo0 = dv; om.hasRSO0 = true; return true; }
        if (getDouble(tok, "ASO",  dv)) { om.aSo  = dv; om.hasASO  = true; return true; }
        if (getDouble(tok, "VSOI", dv)) { om.vSoi = dv; om.hasVSOI = true; return true; }
        if (getDouble(tok, "RSOI0",dv)) { om.rSoi0= dv; om.hasRSOI0= true; return true; }
        if (getDouble(tok, "ASOI", dv)) { om.aSoi = dv; om.hasASOI = true; return true; }
        if (getDouble(tok, "RC0",  dv)) { om.rC0  = dv; om.hasRC0  = true; return true; }
        // Absolute radii (fm)
        if (getDouble(tok, "R",    dv)) { om.r    = dv; om.hasR    = true; return true; }
        if (getDouble(tok, "RI",   dv)) { om.rI   = dv; om.hasRI   = true; return true; }
        if (getDouble(tok, "RSI",  dv)) { om.rSi  = dv; om.hasRSI  = true; return true; }
        if (getDouble(tok, "RSO",  dv)) { om.rSo  = dv; om.hasRSO  = true; return true; }
        if (getDouble(tok, "RSOI", dv)) { om.rSoi = dv; om.hasRSOI = true; return true; }
        if (getDouble(tok, "RC",   dv)) { om.rC   = dv; om.hasRC   = true; return true; }
        // Folded Coulomb charge-sphere radii: absolute (RCP/RCT) or reduced (RC0P/RC0T)
        if (getDouble(tok, "RCP",  dv)) { om.chargeRadiusProj    = dv; om.hasChargeRadiusProj    = true; return true; }
        if (getDouble(tok, "RCT",  dv)) { om.chargeRadiusTarget  = dv; om.hasChargeRadiusTarget  = true; return true; }
        if (getDouble(tok, "RC0P", dv)) { om.chargeRadius0Proj   = dv; om.hasChargeRadius0Proj   = true; return true; }
        if (getDouble(tok, "RC0T", dv)) { om.chargeRadius0Target = dv; om.hasChargeRadius0Target = true; return true; }
        // Also accept "W" as alias for vI
        if (getDouble(tok, "W",    dv)) { om.vI   = dv; om.hasVI   = true; return true; }

        // Handle bare "KEY=" followed by value in next token
        auto tryBare = [&](const std::string& key, double& destination, bool& flag) -> bool {
            if (isBareKey(tok, key) && i + 1 < toks.size()) {
                try { destination = std::stod(toks[i+1]); flag = true; i++; return true; } catch (...) {}
            }
            return false;
        };
        if (tryBare("V",    om.V,    om.hasV))    return true;
        if (tryBare("R0",   om.r0,   om.hasR0))   return true;
        if (tryBare("A",    om.a,    om.hasA))    return true;
        if (tryBare("VI",   om.vI,   om.hasVI))   return true;
        if (tryBare("RI0",  om.rI0,  om.hasRI0))  return true;
        if (tryBare("AI",   om.aI,   om.hasAI))   return true;
        if (tryBare("VSI",  om.vSi,  om.hasVSI))  return true;
        if (tryBare("rSi0", om.rSi0, om.hasRSI0)) return true;
        if (tryBare("ASI",  om.aSi,  om.hasASI))  return true;
        if (tryBare("VSO",  om.vSo,  om.hasVSO))  return true;
        if (tryBare("RSO0", om.rSo0, om.hasRSO0)) return true;
        if (tryBare("ASO",  om.aSo,  om.hasASO))  return true;
        if (tryBare("VSOI", om.vSoi, om.hasVSOI)) return true;
        if (tryBare("RSOI0",om.rSoi0,om.hasRSOI0))return true;
        if (tryBare("ASOI", om.aSoi, om.hasASOI)) return true;
        if (tryBare("RC0",  om.rC0,  om.hasRC0))  return true;
        if (tryBare("R",    om.r,    om.hasR))    return true;
        if (tryBare("RI",   om.rI,   om.hasRI))   return true;
        if (tryBare("RSI",  om.rSi,  om.hasRSI))  return true;
        if (tryBare("RSO",  om.rSo,  om.hasRSO))  return true;
        if (tryBare("RSOI", om.rSoi, om.hasRSOI)) return true;
        if (tryBare("RC",   om.rC,   om.hasRC))   return true;
        if (tryBare("RCP",  om.chargeRadiusProj,    om.hasChargeRadiusProj))    return true;
        if (tryBare("RCT",  om.chargeRadiusTarget,  om.hasChargeRadiusTarget))  return true;
        if (tryBare("RC0P", om.chargeRadius0Proj,   om.hasChargeRadius0Proj))   return true;
        if (tryBare("RC0T", om.chargeRadius0Target, om.hasChargeRadius0Target)) return true;
        if (tryBare("W",    om.vI,   om.hasVI))   return true;
    }
    return false;
}

// ============================================================================
// tryGlobalToken() — one global keyword token (lMax, elab, angles, switches, ...),
// valid anywhere. Handles both "KEY=VALUE" and "KEY= VALUE" forms.
// ============================================================================
bool InputParser::tryGlobalToken(const std::vector<std::string>& toks, size_t& i) {
    {
        const std::string& tok = toks[i];
        std::string u = toUpper(tok);
        double dv; int iv;

        // --- Handle "KEY=VALUE" single-token forms ---
        if (getInt(tok,    "LMAX",       iv)) { d_.lMax       = iv; return true; }
        if (getInt(tok,    "LMIN",       iv)) { d_.lMin       = iv; return true; }
        if (getInt(tok,    "LSTEP",      iv)) { d_.lStep      = iv; return true; }
        if (getInt(tok,    "MAXLEXTRAP", iv)) { d_.maxLExtrap = iv; return true; }
        if (getInt(tok,    "LMAXADD",   iv)) { d_.lMaxAdditional    = iv; return true; }
        if (getInt(tok,    "PRINT",      iv)) { d_.printLevel= iv; return true; }
        if (getDouble(tok, "ASYMPTOPIA", dv)) { d_.asymptopia = dv; return true; }
        if (getDouble(tok, "STEPSPER",   dv)) { d_.stepsPer   = dv; return true; }
        if (getDouble(tok, "ELAB",       dv)) { d_.eLab       = dv; return true; }
        if (getDouble(tok, "ECM",        dv)) { d_.eCm        = dv; return true; }
        if (getDouble(tok, "ANGLEMIN",   dv)) { d_.angleMin  = dv; d_.hasAngleMin   = true; return true; }
        if (getDouble(tok, "ANGLEMAX",   dv)) { d_.angleMax  = dv; d_.hasAngleMax   = true; return true; }
        if (getDouble(tok, "ANGLESTEP",  dv)) { d_.angleStep = dv; d_.hasAngleStep = true; return true; }
        if (getDouble(tok, "ANGLESTE",   dv)) { d_.angleStep = dv; d_.hasAngleStep = true; return true; }
        if (getDouble(tok, "BELX",       dv)) { d_.belx       = dv; return true; }
        if (getDouble(tok, "BETACOUL",   dv)) { d_.betaCoul   = dv; return true; }
        if (getDouble(tok, "BETA",       dv)) { d_.beta = dv; d_.hasBeta = true; return true; }
        if (getDouble(tok, "BETANUCL",   dv)) { d_.beta = dv; d_.hasBeta = true; return true; }
        if (getDouble(tok, "SPFACT",     dv)) { d_.spFactor     = dv; return true; }
        if (getDouble(tok, "SPFACP",     dv)) { d_.spFactorProj     = dv; return true; }

        // --- Handle bare "KEY=" followed by value in next token ---
        auto tryBareInteger = [&](const std::string& key, int& destination) -> bool {
            if (isBareKey(tok, key) && i + 1 < toks.size()) {
                try { destination = std::stoi(toks[i+1]); i++; return true; } catch (...) {}
            }
            return false;
        };
        auto tryBareDouble = [&](const std::string& key, double& destination) -> bool {
            if (isBareKey(tok, key) && i + 1 < toks.size()) {
                try { destination = std::stod(toks[i+1]); i++; return true; } catch (...) {}
            }
            return false;
        };

        if (tryBareDouble("ELAB",       d_.eLab))       return true;
        if (tryBareDouble("ECM",        d_.eCm))        return true;
        if (tryBareDouble("ASYMPTOPIA", d_.asymptopia)) return true;
        if (tryBareDouble("STEPSPER",   d_.stepsPer))   return true;
        if (tryBareDouble("ANGLEMIN",   d_.angleMin))  { d_.hasAngleMin   = true; return true; }
        if (tryBareDouble("ANGLEMAX",   d_.angleMax))  { d_.hasAngleMax   = true; return true; }
        if (tryBareDouble("ANGLESTEP",  d_.angleStep)) { d_.hasAngleStep = true; return true; }
        if (tryBareDouble("BELX",       d_.belx))       return true;
        if (tryBareDouble("BETA",       d_.beta))     { d_.hasBeta = true; return true; }
        if (tryBareDouble("BETANUCL",   d_.beta))     { d_.hasBeta = true; return true; }
        if (tryBareInteger("LMAX",       d_.lMax))       return true;
        if (tryBareInteger("LMIN",       d_.lMin))       return true;
        if (tryBareInteger("LSTEP",      d_.lStep))      return true;
        if (tryBareInteger("MAXLEXTRAP", d_.maxLExtrap)) return true;
        if (tryBareInteger("LMAXADD",   d_.lMaxAdditional))    return true;
        if (tryBareInteger("PRINT",      d_.printLevel)) return true;

        // --- ASYMPTOPIA as standalone keyword (no '='), value is next token ---
        if (u == "ASYMPTOPIA" && i + 1 < toks.size()) {
            try { d_.asymptopia = std::stod(toks[i+1]); i++; } catch (...) {}
            return true;
        }

        // Switches handled by PtolemyCpp: angle frame and radius convention.
        {
            std::string c = KeywordTable::canonical(tok);
            if (c == "R0TARG") c = "R0TARGET";   // accepted by older PtolemyCpp decks
            int number = 0, value = 0;
            if (tok.find('=') == std::string::npos &&
                KeywordTable::switchSetting(c, number, value)) {
                if (number == 16) { d_.outputInLab = value; return true; }   // LABANGLES / CMANGLES
                // Step commands (GRIDSETUP, RADIALINTEGRALS, LINTERPOLATIONS,
                // CROSSSECTIONS, ...): Fortran runs one stage at a time on
                // request; PtolemyCpp always runs every stage, so accept them.
                if (number == 11 && value >= 10) return true;
                if (number == 19) { d_.r0Type      = value; return true; }   // R0DEFAULT/R0TARGET/R0SUM/R0MTOT
            }
        }

        // JBIGA=0+ at top level
        if (u.rfind("JBIGA=", 0) == 0) {
            std::string jStr = u.substr(6);
            int twoJ = 0;
            if (parseHalfInt(jStr, twoJ)) {
                d_.jBigA = twoJ;
            }
            return true;
        }
        // Bare JBIGA= followed by value
        if (u == "JBIGA=" && i + 1 < toks.size()) {
            int twoJ = 0;
            if (parseHalfInt(toks[i+1], twoJ)) {
                d_.jBigA = twoJ; i++;
            }
            return true;
        }
    }
    return false;
}


// ============================================================================
// Token-level parsing (Fortran CONTRL semantics)
// ============================================================================

namespace {
bool looksLikeValue(const std::string& t) {
    if (t.empty()) return false;
    char c = t[0];
    return std::isdigit((unsigned char)c) || c == '.' || c == '-' || c == '+';
}

// Fortran value keywords with no dedicated ParsedInput field, and the
// Reaction field each one sets (the same fields PARAMETERSET writes).
// Integer keywords are stored as double and cast when applied.
struct GenericKey { const char* name; void (*apply)(Reaction&, double); };
const GenericKey kGenericKeys[] = {
    {"ACCURACY", [](Reaction& r, double v) { r.integrationGrid.accuracy = v; }},
    {"INELASAC", [](Reaction& r, double v) { r.integrationGrid.accuracyInel = v; }},
    {"DWCUTOFF", [](Reaction& r, double v) { r.integrationGrid.dwCutoff = v; }},
    {"SUMPOINT", [](Reaction& r, double v) { r.integrationGrid.sumDensity = v; }},
    {"SUMMAX",   [](Reaction& r, double v) { r.integrationGrid.sumMax = v; }},
    {"SUMMID",   [](Reaction& r, double v) { r.integrationGrid.sumMid = v; }},
    {"SUMMIN",   [](Reaction& r, double v) { r.integrationGrid.sumMin = v; }},
    {"STEPSIZE", [](Reaction& r, double v) { r.integrationGrid.stepSize = v; }},
    {"GAMMASUM", [](Reaction& r, double v) { r.rxn.gammaSum = v; }},
    {"GAMMADIF", [](Reaction& r, double v) { r.rxn.gammaDif = v; }},
    {"BOUNDASY", [](Reaction& r, double v) { r.integrationGrid.boundAsy = v; }},
    {"SCATASYM", [](Reaction& r, double v) { r.integrationGrid.scatAsy = v; }},
    {"LMINMULT", [](Reaction& r, double v) { r.opticalPotentialParams.alMnMt = v; }},
    {"LMAXMULT", [](Reaction& r, double v) { r.opticalPotentialParams.alMxMt = v; }},
    {"PHIMID",   [](Reaction& r, double v) { r.integrationGrid.phiMid = v; }},
    {"MIDMULT",  [](Reaction& r, double v) { r.integrationGrid.midpointFactor = v; }},
    {"NPSUM",    [](Reaction& r, double v) { r.gridData.nPhiSum = (int)v; }},
    {"NPDIF",    [](Reaction& r, double v) { r.gridData.nPhiDifference = (int)v; }},
    {"NPPHI",    [](Reaction& r, double v) { r.gridData.nPhiPoints = (int)v; }},
    {"NPHIADD",  [](Reaction& r, double v) { r.gridData.nPhiAdditional = (int)v; }},
    {"LMINSUB",  [](Reaction& r, double v) { r.integrationGrid.lMinSub = (int)v; }},
    {"NPCOULOM", [](Reaction& r, double v) { r.integrationGrid.nCoulombPoints = (int)v; }},
    {nullptr, nullptr} };

const GenericKey* findGenericKey(const std::string& canon) {
    for (int k = 0; kGenericKeys[k].name; k++)
        if (canon == kGenericKeys[k].name) return &kGenericKeys[k];
    return nullptr;
}

// PARAM1..PARAM20 at top level -> linkuleParams.PARAM_arr (0-based; slot 5
// is unused, PARAM6..20 are slots 6..20 — see defaults.cpp).
int paramSlot(const std::string& canon) {
    if (canon.rfind("PARAM", 0) != 0 || canon.size() < 6) return -1;
    int n = 0;
    for (size_t k = 5; k < canon.size(); k++) {
        if (!std::isdigit((unsigned char)canon[k])) return -1;
        n = 10 * n + (canon[k] - '0');
    }
    if (n >= 1 && n <= 5) return n - 1;
    if (n >= 6 && n <= 20) return n;
    return -1;
}
}  // namespace

// "KEY value" (no '=') -> "KEY=value" when KEY is a Fortran float/integer/spin
// keyword, so every keyword accepts the space-separated form Fortran allows.
std::vector<std::string> InputParser::mergeKeyValueTokens(const std::vector<std::string>& toks) {
    std::vector<std::string> out;
    for (size_t i = 0; i < toks.size(); i++) {
        const std::string& t = toks[i];
        if (t.find('=') == std::string::npos && !looksLikeValue(t) && i + 1 < toks.size() &&
            toks[i+1].find('=') == std::string::npos && looksLikeValue(toks[i+1])) {
            FortranKeywordKind k = KeywordTable::kind(KeywordTable::canonical(t));
            if (k == FortranKeywordKind::Float || k == FortranKeywordKind::Integer ||
                k == FortranKeywordKind::J) {
                out.push_back(t + "=" + toks[i+1]);
                i++;
                continue;
            }
        }
        out.push_back(t);
    }
    return out;
}

// Process the keyword part of a line. A ';' anywhere ends the current block
// (Fortran); text after it is processed at top level.
bool InputParser::parseTokens(const std::string& text) {
    size_t start = 0;
    while (start <= text.size()) {
        size_t semi = text.find(';', start);
        std::string seg = text.substr(start, semi == std::string::npos ? std::string::npos : semi - start);
        auto toks = mergeKeyValueTokens(tokenize(seg));
        for (size_t i = 0; i < toks.size(); i++) handleToken(toks, i);
        if (semi == std::string::npos) break;
        if (inBlock_) {
            // ';' closing a PROJECTILE/TARGET/INCOMING/OUTGOING block
            inBlock_ = false;
            section_ = Section::TOPLEVEL;
        } else {
            // ';' at top level: run the calculation defined so far
            endCalculation();
        }
        start = semi + 1;
    }
    return true;
}

void InputParser::openBlock(Section s) {
    section_ = s;
    inBlock_ = true;
    switch (s) {
        case Section::PROJECTILE: d_.projectileBs.set = true; break;
        case Section::TARGET:     d_.targetBs.set = true;     break;
        case Section::INCOMING:   d_.incoming.set = true;     break;
        case Section::OUTGOING:   d_.outgoing.set = true;     break;
        default: break;
    }
    // Potential keywords given at top level apply to this (the next) channel.
    if (!d_.pendingBlockTokens.empty()) {
        std::vector<std::string> pending;
        pending.swap(d_.pendingBlockTokens);
        for (size_t i = 0; i < pending.size(); i++) handleToken(pending, i);
    }
}

void InputParser::handleToken(const std::vector<std::string>& toks, size_t& i) {
    switch (section_) {
        case Section::PROJECTILE: if (tryBsToken(toks, i, d_.projectileBs)) return; break;
        case Section::TARGET:     if (tryBsToken(toks, i, d_.targetBs))     return; break;
        case Section::INCOMING:   if (tryOmToken(toks, i, d_.incoming))     return; break;
        case Section::OUTGOING:   if (tryOmToken(toks, i, d_.outgoing))     return; break;
        default: break;
    }
    if (tryGlobalToken(toks, i)) return;
    if (tryGenericToken(toks, i)) return;
    if (section_ == Section::TOPLEVEL) {
        // A potential / bound-state keyword outside any block: keep it for the
        // next block (Fortran keeps keyword values until the channel is set up).
        size_t j = i;
        ParsedInput::OMParams om;
        ParsedInput::BSParams bs;
        if (tryOmToken(toks, j, om) || (j = i, tryBsToken(toks, j, bs))) {
            for (size_t k = i; k <= j; k++) d_.pendingBlockTokens.push_back(toks[k]);
            i = j;
            return;
        }
    }
    warnToken(toks, i);
}

// Fortran value keywords without a dedicated field (see kGenericKeys) and
// PARAM1..PARAM20 outside a bound-state block.
bool InputParser::tryGenericToken(const std::vector<std::string>& toks, size_t& i) {
    const std::string& tok = toks[i];
    size_t eq = tok.find('=');
    if (eq == std::string::npos || eq == 0) return false;
    std::string canon = KeywordTable::canonical(tok.substr(0, eq));
    const GenericKey* g = findGenericKey(canon);
    int slot = g ? -1 : paramSlot(canon);
    if (!g && slot < 0) return false;
    std::string valStr = tok.substr(eq + 1);
    size_t next = i;
    if (valStr.empty()) {
        if (i + 1 >= toks.size()) return false;
        valStr = toks[i + 1];
        next = i + 1;
    }
    double v;
    try { v = std::stod(valStr); } catch (...) { return false; }
    d_.overrides.push_back({canon, v, !d_.paramsetSeen});
    i = next;
    return true;
}

// Report a token nothing above accepted, and skip the value(s) that belong to it.
void InputParser::warnToken(const std::vector<std::string>& toks, size_t& i) {
    const std::string& tok = toks[i];
    if (looksLikeValue(tok)) {
        std::fprintf(stderr, "ptolemy: warning: line %d: value '%s' does not follow a keyword; ignored\n",
                     lineNo_, tok.c_str());
        return;
    }
    size_t eq = tok.find('=');
    std::string key = (eq == std::string::npos) ? tok : tok.substr(0, eq);
    size_t paren = key.find('(');
    if (paren != std::string::npos) key = key.substr(0, paren);
    std::string canon = KeywordTable::canonical(key);
    FortranKeywordKind k = KeywordTable::kind(canon);
    // Coupled-channels input: CHANNELS(...), COUPLING(...), TRANSITION(...).
    // One warning, then skip the whole argument list (it may continue on
    // following lines until the parentheses balance).
    if (canon == "CHANNELS" || canon == "COUPLING" || canon == "TRANSIST") {
        std::fprintf(stderr, "ptolemy: warning: line %d: coupled-channels input '%s(...)' "
                     "is not supported by PtolemyCpp; ignored\n", lineNo_, key.c_str());
        int depth = 0;
        for (size_t j = i; j < toks.size(); j++)
            for (char c : toks[j]) depth += (c == '(') - (c == ')');
        i = toks.size() - 1;
        if (depth > 0) skipParenDepth_ = depth;
        return;
    }
    if (k == FortranKeywordKind::None)
        std::fprintf(stderr, "ptolemy: warning: line %d: unrecognised keyword '%s' "
                     "(Fortran Ptolemy: MISSPELLED KEYWORD); ignored\n", lineNo_, key.c_str());
    else
        std::fprintf(stderr, "ptolemy: warning: line %d: keyword '%s' (Fortran %s keyword %s) "
                     "is not supported by PtolemyCpp; ignored\n",
                     lineNo_, key.c_str(), KeywordTable::kindName(k), canon.c_str());
    // Skip the value(s): "KEY= value", or the arguments of a control keyword,
    // or the numbers after an unknown word.
    if (eq != std::string::npos && eq + 1 == tok.size()) {
        if (i + 1 < toks.size()) i++;
        return;
    }
    if (k == FortranKeywordKind::Control) {
        // Commands whose arguments are names/keywords/values: take the rest of
        // the segment. ALLOCATE/DATA/BETAP/BETAT also take following lines of
        // numbers.
        static const char* const wholeSegment[] = {
            "UNDEFINE", "ALLOCATE", "DATA", "KEEP", "FREE", "CLEAR", "COPY",
            "RENAME", "GET", "BIMULT", "NUMRNUM", "NRNLIMS", "LISTKEYS",
            "KEYWORDS", "BETAP", "BETAT", nullptr };
        bool whole = false;
        for (int w = 0; wholeSegment[w]; w++) if (canon == wholeSegment[w]) whole = true;
        if (canon == "ALLOCATE" || canon == "DATA" || canon == "BETAP" || canon == "BETAT")
            skipValueLines_ = true;
        if (whole) { i = toks.size() - 1; return; }
        // Others (WRITENS names..., REALPOTENTIAL name, DUMPR8 name): skip
        // arguments up to the next word that is itself a keyword.
        while (i + 1 < toks.size()) {
            const std::string& nt = toks[i + 1];
            size_t neq = nt.find('=');
            std::string nk = KeywordTable::canonical(neq == std::string::npos ? nt : nt.substr(0, neq));
            if (!looksLikeValue(nt) && KeywordTable::kind(nk) != FortranKeywordKind::None) break;
            i++;
        }
        return;
    }
    if (eq == std::string::npos && k == FortranKeywordKind::None) {
        while (i + 1 < toks.size() && looksLikeValue(toks[i + 1])) i++;
    }
}

void InputParser::applyOverrides(const ParsedInput& d, Reaction& reaction, bool beforeParamset) {
    for (const auto& o : d.overrides) {
        if (o.beforeParamset != beforeParamset) continue;
        if (const GenericKey* g = findGenericKey(o.key)) { g->apply(reaction, o.value); continue; }
        int slot = paramSlot(o.key);
        if (slot >= 0) reaction.linkuleParams.PARAM_arr[slot] = o.value;
    }
}

// ============================================================================
// Helper: stuff a string into INPBUF so nxWord/nxValue/REACTN can read it
// ============================================================================
static void stuffInpbuf(const std::string& line) {
    int len = (int)std::min(line.size(), (size_t)iBufSize);
    for (int i = 1; i <= len; i++) inputBuffer.iBuf[i] = line[i-1];
    for (int i = len + 1; i <= iBufSize; i++) inputBuffer.iBuf[i] = ' ';
    // Find nOch (last non-blank)
    inputBuffer.nOch = len;
    while (inputBuffer.nOch > 1 && inputBuffer.iBuf[inputBuffer.nOch] == ' ') inputBuffer.nOch--;
    inputBuffer.inCh = 1;
}

// Helper: set OM params in FLOAT_common from a ParsedInput::OMParams block.
// Uses the `has<X>` flags (set true by parseKeyvals when the user explicitly
// wrote the keyword) so that `VSI=0.0` correctly clears the prior-channel
// value, distinct from the user simply omitting VSI.
static void setOMparams(const ParsedInput::OMParams& om, Reaction& reaction) {
    auto& p = reaction.opticalPotentialParams;
    const double undef = reaction.internalState.undefValue;
    if (om.hasV)    reaction.opticalPotentialParams.V    = om.V;
    if (om.hasR0)   reaction.opticalPotentialParams.R0   = om.r0;
    // Absolute radii (fm): SETPOT uses the absolute value when the reduced one
    // is undefined, so clear the reduced radius unless it was given too.
    if (om.hasR    && !om.hasR0)    { reaction.integrationGrid.R = om.r; p.R0 = undef; }
    if (om.hasRI   && !om.hasRI0)   { p.rI   = om.rI;   p.rI0   = undef; }
    if (om.hasRSI  && !om.hasRSI0)  { p.rSi  = om.rSi;  p.rSi0  = undef; }
    if (om.hasRSO  && !om.hasRSO0)  { p.rSo  = om.rSo;  p.rSo0  = undef; }
    if (om.hasRSOI && !om.hasRSOI0) { p.rSoi = om.rSoi; p.rSoi0 = undef; }
    if (om.hasRC   && !om.hasRC0)   { p.rC   = om.rC;   p.rC0   = undef; }
    // Folded Coulomb radii; a reduced radius given in the block wins.
    if (om.hasChargeRadius0Proj)   p.chargeRadius0Proj   = om.chargeRadius0Proj;
    else if (om.hasChargeRadiusProj)   { p.chargeRadiusProj   = om.chargeRadiusProj;   p.chargeRadius0Proj   = undef; }
    if (om.hasChargeRadius0Target) p.chargeRadius0Target = om.chargeRadius0Target;
    else if (om.hasChargeRadiusTarget) { p.chargeRadiusTarget = om.chargeRadiusTarget; p.chargeRadius0Target = undef; }
    if (om.hasA)    reaction.opticalPotentialParams.A    = om.a;
    if (om.hasVI)   reaction.opticalPotentialParams.vI   = om.vI;
    if (om.hasRI0)  reaction.opticalPotentialParams.rI0  = om.rI0;
    if (om.hasAI)   reaction.opticalPotentialParams.aI   = om.aI;
    if (om.hasVSI)  reaction.opticalPotentialParams.vSi  = om.vSi;
    if (om.hasRSI0) reaction.opticalPotentialParams.rSi0 = om.rSi0;
    if (om.hasASI)  reaction.opticalPotentialParams.aSi  = om.aSi;
    if (om.hasVSO)  reaction.opticalPotentialParams.vSo  = om.vSo;
    if (om.hasRSO0) reaction.opticalPotentialParams.rSo0 = om.rSo0;
    if (om.hasASO)  reaction.opticalPotentialParams.aSo  = om.aSo;
    if (om.hasVSOI) reaction.opticalPotentialParams.vSoi = om.vSoi;
    if (om.hasRSOI0)reaction.opticalPotentialParams.rSoi0= om.rSoi0;
    if (om.hasASOI) reaction.opticalPotentialParams.aSoi = om.aSoi;
    if (om.hasRC0)  reaction.opticalPotentialParams.rC0  = om.rC0;
}

// Helper: the 3-statement head shared by the CONTRL incoming/outgoing channel-setup
// paths — flag the next block, push OM params (when present), then trigger setChannel.
static void applyOMandSetChannel(int channel, const ParsedInput::OMParams& om,
                                 Reaction& reaction, int& returnCode) {
    reaction.flags.hasNextBlock = channel;
    if (om.set) setOMparams(om, reaction);
    reaction.setChannel(channel, returnCode);
}

// Helper: apply OM params + set scattering channel, run SETPOT and scattering
// waves, then mark iDone. Returns false (caller should return) on setChannel or
// SETPOT failure. tag is " [inelastic]" for the CONTRL inelastic path, "" otherwise.
// Caller keeps its own clearChannel(channel) (provenance comments differ per site).
static bool setupScatteringChannel(int channel, const ParsedInput::OMParams& om,
                                   Reaction& reaction, int& returnCode, const char* tag) {
    applyOMandSetChannel(channel, om, reaction, returnCode);
    if (returnCode == 0) {
        std::fprintf(stderr, "applyToCommons: reaction.setChannel(%d)%s failed\n", channel, tag);
        return false;
    }
    if (!reaction.setupOpticalPotential()) {
        std::fprintf(stderr, "applyToCommons: SETPOT(%d)%s failed\n", channel, tag);
        return false;
    }
    reaction.internalState.waveChannel = channel - 2;   // ch3->1, ch4->2
    reaction.distortedWave.scatteringSolver.setupScatteringWaves(returnCode, 0, reaction);
    reaction.internalState.iDone |= (1 << (channel - 1));
    return true;
}

// Helper: set BS (bound state) potential params in FLOAT_common.
// Uses `has<X>` flags so explicit `=0.0` overrides distinguish from the user
// omitting the keyword (same pattern as setOMparams).
static void setBSparams(const ParsedInput::BSParams& bs, Reaction& reaction) {
    if (bs.hasV)    reaction.opticalPotentialParams.V   = bs.V;
    // R / RC are absolute radii in fm; R0 / RC0 are reduced radii (x A^1/3).
    // As in Fortran SETPOT, R0 wins when both are given; an absolute R must
    // leave R0 undefined so setupOptical uses it as is. (Treating R as R0, as
    // done before, made "R = 1" a 1.26 fm well for the deuteron and changed
    // 40Ca(d,3He) by 6%.)
    if (bs.hasR0) {
        reaction.opticalPotentialParams.R0 = bs.r0;
    } else if (bs.hasR) {
        reaction.integrationGrid.R = bs.r;
        reaction.opticalPotentialParams.R0 = reaction.internalState.undefValue;
    }
    if (bs.hasA)    reaction.opticalPotentialParams.A   = bs.a;
    if (bs.hasVSO)  reaction.opticalPotentialParams.vSo = bs.vSo;
    if (bs.hasRSO0) reaction.opticalPotentialParams.rSo0= bs.rSo0;
    else if (bs.hasRSO) {
        reaction.opticalPotentialParams.rSo  = bs.rSo;
        reaction.opticalPotentialParams.rSo0 = reaction.internalState.undefValue;
    }
    if (bs.hasASO)  reaction.opticalPotentialParams.aSo = bs.aSo;
    for (int k = 0; k < 5; k++)
        if (bs.hasParam[k]) reaction.linkuleParams.PARAM_arr[k] = bs.param[k];
    if (bs.hasRC0) {
        reaction.opticalPotentialParams.rC0 = bs.rC0;
    } else if (bs.hasRC) {
        reaction.opticalPotentialParams.rC  = bs.rC;
        reaction.opticalPotentialParams.rC0 = reaction.internalState.undefValue;
    }
}

// ============================================================================
// applyInputOverrides() — trivial direct-write field overrides only.
//
// These are the parsed values that map 1:1 onto a Reaction-class field with no
// transformation needed. Extracted from applyToCommons() so that future
// refactors can call this standalone (e.g. once setChannel/SETPOT/BOUND no longer
// require the rest of applyToCommons' DEFALT/REACTN/PARAM chain).
//
// Anything that needs masstable lookups, pool allocations, or potential
// construction does NOT belong here — keep it in applyToCommons().
// ============================================================================
void InputParser::applyInputOverrides(Reaction& reaction) {
    const auto& d = d_;

    if (d.r0Type >= 0)       reaction.flags.r0Type           = d.r0Type;
    if (d.outputInLab >= 0)  reaction.flags.outputInLab      = d.outputInLab;
    if (d.spFactor >= 0.0)     reaction.spec.specFactorTgt  = d.spFactor;
    if (d.spFactorProj >= 0.0)     reaction.spec.specFactorProj = d.spFactorProj;
    if (d.lMax >= 0)         reaction.angMom.lMax             = d.lMax;
    if (d.lMin >= 0)         reaction.angMom.lMin             = d.lMin;
    if (d.lStep > 0)         reaction.integrationGrid.lStep            = d.lStep;
    if (d.maxLExtrap >= 0)   reaction.integrationGrid.maxLExtrap           = d.maxLExtrap;
    if (d.lMaxAdditional > 0)       reaction.angMom.lMaxAdditional    = d.lMaxAdditional;
    if (d.asymptopia > 0)    reaction.integrationGrid.asymptopia   = d.asymptopia;
    if (d.stepsPer > 0)      reaction.integrationGrid.stepsPerUnit = d.stepsPer;
    if (d.printLevel > 0)   reaction.flags.printLevel           = d.printLevel;

    // Only override angle params if explicitly specified in the input
    if (d.hasAngleMin)   reaction.rxn.angleMin  = d.angleMin;
    if (d.hasAngleMax)   reaction.rxn.angleMax  = d.angleMax;
    if (d.hasAngleStep) reaction.rxn.angleStep = d.angleStep;

    // JBIGA (= js[3] = J of target nucleus = particle 3 in PTOLEMY indexing).
    // Only override when given; otherwise keep the mass-table ground-state spin.
    if (d.jBigA >= 0 && !d.isElastic)
        reaction.angMom.js[3] = d.jBigA;
}

// ============================================================================
// applyToCommons() — bypass CONTRL entirely
//
// Supports: transfer (d,p / p,d / 3He,a), elastic (CHANNEL: format),
//           inelastic (p,p' / d,d' / a,a').
//
// Flow:
//   DEFALT → (CHANEL or REACTN) → PARAM → global params → ISTART
//   → per-channel SETCHN+SETPOT+BOUND/WAVSET+CLRCHN
// ============================================================================
void InputParser::applyToCommons(Reaction& reaction) {
    const auto& d = d_;

    // -----------------------------------------------------------------------
    // 1. DEFALT
    // -----------------------------------------------------------------------
    // KFRMTP/IBRNSB/ISAVSM batch + IBSPAS + IASYMP/ICHECK/MASTYP/ITSO + IFIT
    // NUMRAN/NBLKSZ/NFIROF) + the 5 write-only IPARM1..IPARM5 trailers
    // → 31 → 30 (NBACK + MAXITR + NAITKN + LOOKST + NVPOLY + MAPSUM +
    // (FITMUL/FITACC/DERIVS/FITRAT) removed + STEP1R/STEP1I folded inline
    // VTR/VTRI/VTL/VTLI/VTP/VTPI (tensor central depths, all 0, no input)
    // RTR/RTRI/RTL/RTLI/RTP/RTPI (tensor radii, dead after central depths
    // RTR0/RTRI0/RTL0/RTLI0/RTP0/RTPI0 (tensor radii-at-zero, same cascade)
    // ATR/ATRI/ATL/ATLI/ATP/ATPI (tensor diffuseness, same cascade) dropped
    reaction.applyDefaults();
    newCard();

    // CLI flag propagation: --fixedLS switches spin-orbit coupling to
    // physics-standard <L*S> form (default is Cleopatra-faithful sigma*L).
    reaction.flags.fixedLS = d.cliFixedLS;

    // -----------------------------------------------------------------------
    // 2a. Elastic: use CHANEL to parse "projectile + target"
    // 2b. Transfer/inelastic: use REACTN
    // -----------------------------------------------------------------------
    if (d.isElastic) {
        // Build "PROJ + TARGET" string for CHANEL
        std::string chstr = d.channelProjectile + " + " + d.channelTarget;
        stuffInpbuf(chstr);
        if (!reaction.setupChannel()) {
            std::fprintf(stderr, "applyToCommons: CHANEL failed on '%s'\n", chstr.c_str());
        }
    } else {
        std::string rLine = d.reactionLine;
        std::string ru = InputParser::toUpper(rLine);
        size_t ePos = ru.find("ELAB=");
        if (ePos == std::string::npos) ePos = ru.find("ECM=");
        if (ePos != std::string::npos) rLine = InputParser::trim(rLine.substr(0, ePos));
        stuffInpbuf(rLine);
        if (!reaction.parseReactionString()) {
            std::fprintf(stderr, "applyToCommons: REACTN failed on '%s'\n", rLine.c_str());
        }
    }

    // -----------------------------------------------------------------------
    // 3. eLab or eCm. set_channels (formerly setChannel) at L450 reads whichever
    // is != undefValue; if both are set, eCm wins. So write only the field the
    // input file specified — leave the other as undefValue (from DEFALT).
    // -----------------------------------------------------------------------
    if (d.eCm >= 0.0) {
        reaction.energies.eCm = d.eCm;
    } else {
        reaction.energies.eLab = d.eLab;
    }

    // -----------------------------------------------------------------------
    // 4. PARAMETERSET
    // -----------------------------------------------------------------------
    // Value keywords given before PARAMETERSET: the set overwrites what it sets.
    applyOverrides(d, reaction, true);
    if (!d.parameterSet.empty()) {
        stuffInpbuf(d.parameterSet);
        if (!reaction.applyParameterSet()) {
            std::fprintf(stderr, "applyToCommons: PARAM('%s') failed\n",
                         d.parameterSet.c_str());
        }
    }

    // -----------------------------------------------------------------------
    // 5. Global parameters (override PARAM defaults)
    // -----------------------------------------------------------------------
    applyInputOverrides(reaction);
    applyOverrides(d, reaction, false);

    // -----------------------------------------------------------------------
    // -----------------------------------------------------------------------

    // -----------------------------------------------------------------------
    // 7. isElastic flag for elastic
    // -----------------------------------------------------------------------
    if (d.isElastic) {
        reaction.flags.isElastic = 1;
    }

    int returnCode = 0;

    // =======================================================================
    // ELASTIC path: one channel (reaction.setChannel(6)), then WAVSET
    // =======================================================================
    if (d.isElastic) {
        reaction.flags.hasNextBlock   = 6;
        reaction.flags.problemType = 6;   // standalone elastic
        reaction.internalState.iDone  = 0;

        if (d.incoming.set) setOMparams(d.incoming, reaction);

        reaction.setChannel(6, returnCode);
        if (returnCode == 0) {
            std::fprintf(stderr, "applyToCommons: reaction.setChannel(6) failed\n");
            return;
        }
        if (!reaction.setupOpticalPotential()) {
            std::fprintf(stderr, "applyToCommons: SETPOT(6) failed\n");
            return;
        }
        reaction.internalState.waveChannel = 1;
        reaction.distortedWave.scatteringSolver.setupScatteringWaves(returnCode, 0, reaction);
        // NOTE: Do NOT call CLRCHN for elastic. In ptolemy, CONTRL sets IGOTO=13
        // and returns directly to main which calls WAVEF. CLRCHN is not called
        // until after WAVEF completes. WAVEF needs R, E, etc. to still be valid.
        reaction.flags.hasNextBlock = 0;
        return;  // caller uses WAVEF for DCS
    }

    // =======================================================================
    // INELASTIC path: two channels (3=INCOMING, 4=OUTGOING), no BS channels
    // CONTRL flow: REACTN → PARAM → DEFINE(BELX) → global → reaction.setChannel(3) → SETPOT → WAVSET
    //              → CLRCHN(3) → reaction.setChannel(4) → SETPOT → WAVSET → CLRCHN(4)
    //              → then computes INGRST→ANGSET→COULST→INRDIN→LINTRP→XSECTN
    // =======================================================================
    if (isInelasticDeck(d)) {
        reaction.flags.problemType = 22;   // inelastic
        reaction.internalState.iDone  = 0;

        // BETA (nuclear deformation) — DEFINE-style, looked up as NAMLOC("BETA").
        if (d.hasBeta) {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%.10g", d.beta);
            stuffInpbuf(buf);
            char8 betaName("BETA    ");
            InputParser::defineArray(betaName, reaction);
        }

        // Store BELX deformation parameter in allocator pool (CONTRL does DEFINE).
        // DEFINE reads values from INPBUF via nxValue.
        // Undefined BETA/BELX/BETACOUL fall back to Fortran's defaults in the
        // inelastic grid setup (BETA = 1 with a warning).
        if (d.belx > 0.0) {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%.10g", d.belx);
            stuffInpbuf(buf);
            char8 belxName("BELX    ");
            InputParser::defineArray(belxName, reaction);
        }

        // BETACOUL (Coulomb deformation) — DEFINE-style allocation, like BELX.
        // probe_print.cpp looks it up via NAMLOC("BETACOUL").
        if (d.betaCoul > 0.0) {
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%.10g", d.betaCoul);
            stuffInpbuf(buf);
            char8 bcName("BETACOUL");
            InputParser::defineArray(bcName, reaction);
        }

        // ---- INCOMING ----
        // In CONTRL, reaction.setChannel(3) is triggered at the ";" that closes the INCOMING
        // block, by which time all OM params have been read into reaction.rxn.
        // Set OM params from d.incoming BEFORE reaction.setChannel(3).
        if (!setupScatteringChannel(3, d.incoming, reaction, returnCode, " [inelastic]")) return;
        reaction.clearChannel(3);
        // After CLRCHN(3) for inelastic, V, R0, A etc. survive
        // (CLRCHN goes via L400 path when iDone==(1<<(3-1))).

        // ---- OUTGOING ----
        // "OUTGOING" triggers reaction.setChannel(4) with OM params still in FLOAT_common
        // from the INCOMING block (they survive CLRCHN(3)).
        // If OUTGOING block has explicit params, they override.
        if (!setupScatteringChannel(4, d.outgoing, reaction, returnCode, " [inelastic]")) return;

        // Match legacy CONTRL: nothing saved/restored around CLRCHN(4).
        // CLRCHN clears E/aM/massProj/massTgt to undefValue (and eLab if
        // wasSet[WasSet::ELab] is set), but its L800 block (stripPickup==0 &&
        // iDone==12) restores all the per-channel-1 values the prologue
        // needs. Saving the OUTGOING-channel values across CLRCHN(4) and
        // re-applying them after pollutes commons relative to legacy.
        reaction.clearChannel(4);

        reaction.flags.hasNextBlock = 0;
        return;  // caller uses elastic→PRBPRT→GETSCT→INGRST→ANGSET→COULST→INRDIN→LINTRP→XSECTN
    }

    // =======================================================================
    // TRANSFER path (d,p / p,d / 3He,a / etc.)
    // Channels: 1=PROJECTILE BS, 2=TARGET BS, 3=INCOMING, 4=OUTGOING
    // =======================================================================
    reaction.flags.problemType = 20;   // assume DWBA transfer
    reaction.internalState.iDone  = 0;

    // ---- Channel 1: PROJECTILE ----
    reaction.flags.hasNextBlock = 1;
    if (d.projectileBs.set) {
        // L omitted: leave it undefined, SETCHN derives it from J and parity.
        if (d.projectileBs.hasL) reaction.internalState.lSpecs[1] = d.projectileBs.l;
        reaction.internalState.nodesP[1] = d.projectileBs.nodes;
        reaction.angMom.L = d.projectileBs.hasL ? d.projectileBs.l : NOTDEF_INT;
        reaction.angMom.nNodes     = d.projectileBs.nodes;
        if (d.projectileBs.j >= 0)
            reaction.angMom.jProj = (int)(2.0 * d.projectileBs.j);
        if (d.projectileBs.jTotal >= 0)
            reaction.angMom.J = (int)(2.0 * d.projectileBs.jTotal);
        if (!d.projectileBs.wavefunction.empty()) {
            stuffInpbuf(d.projectileBs.wavefunction);
            char8 wfKey("WAVEFUNC");
            reaction.loadLinkule(wfKey);
        }
        setBSparams(d.projectileBs, reaction);
    }
    reaction.setChannel(1, returnCode);
    if (returnCode == 0) {
        std::fprintf(stderr, "applyToCommons: reaction.setChannel(1) failed\n");
        return;
    }
    // After reaction.setChannel(1) we know stripPickup
    reaction.flags.problemType = (reaction.internalState.stripPickup == 0) ? 22 : 20;

    if (!reaction.setupOpticalPotential()) {
        std::fprintf(stderr, "applyToCommons: SETPOT(1) failed\n");
        return;
    }
    reaction.internalState.boundChannel = 1;
    // E= card overrides the mass-derived binding energy (channel_setup.cpp:236),
    // e.g. to force a weakly-bound form factor for an above-threshold state.
    if (d.projectileBs.hasE) reaction.energies.E = d.projectileBs.E;
    reaction.boundState.solve(returnCode, reaction);
    reaction.internalState.iDone |= (1 << 0);
    reaction.clearChannel(1);

    // ---- Channel 2: TARGET ----
    // For reaction.setChannel(2) the boundIndex index depends on stripPickup:
    //   stripping (>0): boundIndex=4 → lSpecs[4], nodesP[4]
    //   pickup    (<0): boundIndex=3 → lSpecs[3], nodesP[3]
    // In both cases JP (jp of the transferred nucleon) goes to reaction.angMom.jProj
    // and reaction.angMom.J (total J of the composite) stays notDefSentinel unless
    // J= is given, so SETCHN takes it from js[boundIndex] (the REACTION line),
    // exactly as Fortran SETCHN does.
    reaction.flags.hasNextBlock = 2;
    if (d.targetBs.set) {
        reaction.angMom.L     = d.targetBs.hasL ? d.targetBs.l : NOTDEF_INT;
        reaction.angMom.nNodes = d.targetBs.nodes;

        if (reaction.internalState.stripPickup > 0) {
            // Stripping: boundIndex=4, IT=3
            if (d.targetBs.hasL) reaction.internalState.lSpecs[4] = d.targetBs.l;
            reaction.internalState.nodesP[4] = d.targetBs.nodes;
            // jp of the transferred nucleon -> jProj (Fortran JP). Do NOT put it in
            // angMom.J: J is the residual's spin, equal to jp only for a spin-0
            // core. Doing so forced e.g. J(28Mg g.s.)=1/2 in 27Mg(1/2+)(d,p), which
            // zeroed every transfer amplitude and crashed xSection.
            if (d.targetBs.j >= 0)
                reaction.angMom.jProj = (int)(2.0 * d.targetBs.j);
        } else {
            // Pickup: boundIndex=3, IT=4
            // reaction.angMom.J is left notDefSentinel → SETCHN uses js[3] = J(target nucleus = 48Ca) = 0
            // jProj = j of the transferred nucleon (the angular momentum being picked up)
            if (d.targetBs.hasL) reaction.internalState.lSpecs[3] = d.targetBs.l;
            reaction.internalState.nodesP[3] = d.targetBs.nodes;
            if (d.targetBs.j >= 0)
                reaction.angMom.jProj = (int)(2.0 * d.targetBs.j);
            // Leave reaction.angMom.J at notDefSentinel so SETCHN uses js[boundIndex=3] = J(composite/target)
        }
        if (d.targetBs.jTotal >= 0)
            reaction.angMom.J = (int)(2.0 * d.targetBs.jTotal);
        if (!d.targetBs.wavefunction.empty()) {
            stuffInpbuf(d.targetBs.wavefunction);
            char8 wfKey("WAVEFUNC");
            reaction.loadLinkule(wfKey);
        }
        setBSparams(d.targetBs, reaction);
    }
    reaction.setChannel(2, returnCode);
    if (returnCode == 0) {
        std::fprintf(stderr, "applyToCommons: reaction.setChannel(2) failed\n");
        return;
    }
    if (!reaction.setupOpticalPotential()) {
        std::fprintf(stderr, "applyToCommons: SETPOT(2) failed\n");
        return;
    }
    reaction.internalState.boundChannel = 2;
    // E= card overrides the mass-derived binding energy (channel_setup.cpp:236),
    // e.g. to force a weakly-bound form factor for an above-threshold state.
    if (d.targetBs.hasE) reaction.energies.E = d.targetBs.E;
    reaction.boundState.solve(returnCode, reaction);
    reaction.internalState.iDone |= (1 << 1);
    reaction.clearChannel(2);

    // ---- Channel 3: INCOMING ----
    if (!setupScatteringChannel(3, d.incoming, reaction, returnCode, "")) return;
    reaction.clearChannel(3);

    // ---- Channel 4: OUTGOING ----
    if (!setupScatteringChannel(4, d.outgoing, reaction, returnCode, "")) return;
    reaction.clearChannel(4);

    reaction.flags.hasNextBlock = 0;
    if ((reaction.internalState.iDone & 15) != 15) {
        std::fprintf(stderr, "applyToCommons: WARNING: IDONE=%d, expected 15\n",
                     reaction.internalState.iDone);
    }
}

// ============================================================================
// dispatchCalculation() — pick the right Reaction class and run it.
//
// Selection rules (matched the legacy ptolemy_main dispatch):
//   isElastic    → Elastic            (single-channel ELASTIC SCATTERING)
//   isInelasticDeck → InelasticReaction  (inelastic DWBA)
//   default      → Transfer           (DWBA pickup/transfer)
// ============================================================================
bool InputParser::isInelasticDeck(const ParsedInput& d) {
    if (d.isElastic) return false;
    if (d.belx > 0.0 || d.hasBeta || d.betaCoul > 0.0) return true;
    // a(x,y)b with x == y: no transfer, so inelastic (Fortran: ISTRIP == 0).
    const std::string& r = d.reactionLine;
    size_t lp = r.find('('), cm = r.find(',', lp), rp = r.find(')', cm);
    if (lp == std::string::npos || cm == std::string::npos || rp == std::string::npos)
        return false;
    std::string a = toUpper(trim(r.substr(lp + 1, cm - lp - 1)));
    std::string b = toUpper(trim(r.substr(cm + 1, rp - cm - 1)));
    return !a.empty() && a == b;
}

bool InputParser::dispatchCalculation(Reaction& reaction) const {
    if (d_.isElastic) return Elastic(reaction).calculate();
    if (isInelasticDeck(d_)) return InelasticReaction(reaction).calculate();
    return Transfer(reaction).calculate();
}



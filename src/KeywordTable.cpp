// KeywordTable.cpp — Fortran Ptolemy keyword tables (copied from CONTRL in
// ptolemy_2019/src/source.f, DATA FLT1/FLT2/INTWRD/JWRDS/SWTWR1/SWTWR2/
// SWTNUM/SWTSET/KEYWRD/ALI1/ALI2). See KeywordTable.h.

#include "KeywordTable.h"
#include <cctype>
#include <cstring>

namespace {

const char* const kFloat[] = {
    "A", "ACCURACY", "AI", "ANGLESTE", "ANGLEMIN",
    "ANGLEMAX", "ASO", "ASOI", "ASYMPTOP", "DELTAVK",
    "DWCUTOFF", "E", "ECM", "ELAB", "E*A",
    "E*B", "E*BIGA", "E*BIGB", "E*X", "GAMMADIF",
    "GAMMASUM", "TAU", "TAUI", "M", "MA",
    "MB", "MBIGA", "MBIGB", "MX", "MXCA",
    "MXCB", "MXCBIGA", "MXCBIGB", "MXCX", "MXCGA",
    "MXCGB", "MXCGBIGA", "MXCGBIGB", "MXCGX", "MP",
    "MT", "Q", "R", "R0", "RC",
    "RC0", "RI", "RI0", "RSO", "RSO0",
    "RSOI", "RSOI0", "SPAM", "SPAMP", "SPAMT",
    "STEPSIZE", "STEP1R", "STEP1I", "SUMMAX", "SUMMID",
    "SUMMIN", "V", "VI", "VSO", "VSOI",
    "FITMULTI", "WRITESTE", "ASI", "RSI", "RSI0",
    "VSI", "MIDMULT", "STEPSPER", "R0E", "RI0E",
    "AE", "AIE", "VE", "VIE", "FITACCUR",
    "LMINMULT", "SPFACP", "SPFACT", "R0ESQ", "RI0ESQ",
    "AESQ", "AIESQ", "VESQ", "VIESQ", "DERIVSTE",
    "FITRATIO", "RCP", "RCT", "RC0P", "RC0T",
    "SUMPOINT", "INELASAC", "COULOMBM", "LMAXMULT", "E*P",
    "E*T", "REALPOWE", "IMAGPOWE", "BOUNDASY", "SCATASYM",
    "VTR", "VTRI", "VTL", "VTLI", "VTPR", "VTPRI",
    "PARAM1", "PARAM2", "PARAM3", "PARAM4", "PARAM5",
    "PARAM6", "PARAM7", "PARAM8", "PARAM9", "PARAM10",
    "PARAM11", "PARAM12", "PARAM13", "PARAM14", "PARAM15",
    "PARAM16", "PARAM17", "PARAM18", "PARAM19", "PARAM20",
    "RTR", "RTRI", "RTL", "RTLI", "RTPR", "RTPRI",
    "RTR0", "RTRI0", "RTL0", "RTLI0", "RTPR0", "RTPRI0",
    "ATR", "ATRI", "ATL", "ATLI", "ATPR", "ATPRI",
    "MXCGP", "MXCGT", "PHIMID", "GAMMAPHI", nullptr };

const char* const kInteger[] = {
    "L", "LMAX", "LMIN", "LOOKSTEP", "LX",
    "MAPSUM", "MAPDIF", "MAXITER", "NAITKEN", "NBACK",
    "NCOSINE", "NODES", "NPDIF", "NPHIADD", "NPPHI",
    "NPSUM", "PRINT", "SIZE", "ZA", "ZB",
    "ZBIGA", "ZBIGB", "ZX", "ZP", "ZT",
    "LSTEP", "LBACK", "MAXLEXTR", "LMAXADD", "MAXFUNCT",
    "REINITIA", "FITMODE", "NUMRANDO", "VPOLYORD", "NPCOULOM",
    "MAXCOULI", "LMINSUB",
    "PARA", "PARB", "PARBIGA", "PARBIGB", "PARX",
    "PARP", "PART", "PARITY",
    "IPARAM1", "IPARAM2", "IPARAM3", "IPARAM4", "IPARAM5",
    "BLOCKSIZ", "MAPPHI", "NFIRSTOF", "LEPSBACK", nullptr };

const char* const kJ[] = {
    "J", "JA", "JB", "JBIGA", "JBIGB",
    "JX", "JP", "SP", "ST",
    "JPARAM1", "JPARAM2", "JPARAM3", nullptr };

struct Switch { const char* name; int number; int value; };
const Switch kSwitch[] = {
    {"SKIPASYM",1,1},{"DOASYMPT",1,0},
    {"CHECKASY",2,1},{"NOCHECKA",2,0},{"ECHO",3,1},{"NOECHO",3,0},
    {"ELASTIC",4,1},{"NOELASTI",4,0},{"FITE",5,0},{"FITV",5,1},{"USEPROJE",6,1},{"USETARGE",6,2},
    {"REALWAVE",7,1},{"COMPLEXW",7,0},{"INTERACT",8,1},{"BATCH",8,0},
    {"LINEAR",9,1},{"QUADRATI",9,0},{"NUCONLY",10,1},{"USECOULO",10,2},{"USESIMPC",10,0},{"USECORE",10,3},
    {"PROJECTI",11,1},{"TARGET",11,2},{"INCOMING",11,3},{"OUTGOING",11,4},
    {"GRIDSETU",11,10},{"RADIALIN",11,11},{"LINTERPO",11,12},{"CROSSSEC",11,13},
    {"DOTEMP1",11,30},{"DOTEMP2",11,31},{"DOTEMP3",11,32},
    {"POWELL65",12,1},{"ROCORD",12,2},{"OCOPTR",12,3},{"LMGENV",12,4},{"DERIVCHE",12,5},
    {"CHECKDER",12,5},{"LMCHOL",12,6},{"MINIM",12,7},{"QUAVER",12,8},{"DAVIDON",12,9},{"FITTER10",12,10},
    {"FITTER11",12,11},{"FITTER12",12,12},{"FITTER13",12,13},
    {"EPOWERS",13,0},{"EPOWER",13,0},{"EINVERSE",13,1},
    {"SAVEMXCR",14,1},{"NOSAVEMX",14,0},{"SAVEF",15,1},{"NOSAVEF",15,0},
    {"LABANGLE",16,1},{"CMANGLES",16,0},{"BOUNDSTA",17,5},{"SCATTERI",17,6},
    {"NZRDWBA",17,20},{"DWBA",17,20},{"FITELAST",17,21},{"INELASTI",17,22},{"COUPLE2",17,23},
    {"CCINELAS",17,24},
    {"TRUEMASS",18,0},{"INTEGERM",18,1},{"FLOATNUM",18,2},
    {"R0DEFAUL",19,0},{"R0TARGET",19,1},{"R0SUM",19,2},{"R0MTOT",19,3},
    {"ONEPASS",20,0},{"MULTIPAS",20,1},{"NEXTPASS",20,2},
    {"SW1ON",21,1},{"SW1OFF",21,0},{"SW2ON",22,1},{"SW2OFF",22,0},{"SW3ON",23,1},{"SW3OFF",23,0},
    {"SCRFILE",24,1},{"NOSCRFIL",24,0},{"BFACTORS",25,0},{"NOBFACTO",25,1},
    {"BLOCKREL",26,0},{"RELATIVE",26,2},{"ABSOLUTE",26,1},
    {"WOODSSAX",27,1},{"LPOWER",27,2},{"LPOWER2",27,3},{"WKBEXTRA",27,4},
    {"LEXTRAP5",27,5},{"LEXTRAP6",27,6},
    {"SUBBORN",28,0},{"NOSUBBOR",28,1},{"ME1STORD",29,0},{"ME2NDORD",29,1},
    {"FORMDERI",30,0},{"FORMASIS",30,1},
    {"NOWRITEW",31,0},{"WRITEWAV",31,1},{"WRITEITE",31,2},{"WRITEELA",31,11},{"WRTELAIT",31,12},
    {"GALILEO",32,0},{"FITZGERA",32,1},{"POTNONRE",33,0},{"POTRELAT",33,1},
    {"NOSAVESI",34,0},{"SAVESITE",34,1},{"SAVEPITE",34,2},{"SAVESPIT",34,3},
    {nullptr,0,0} };

const char* const kControl[] = {
    "LISTKEYS", "RETURN", "RENAME", "REACTION", "HEADER",
    "PRINTFIT", "KEEP", "CLEAR", "RESET", "PRINTWAV",
    "DUMPR8", "DUMPR4", "NSCATALO", "FREE", "NUMRNUM",
    "CALLTSO", "BETA", "UNDEFINE", "PARAMETE", "KEYWORDS",
    "DUMPI2", "NSSTATUS", "ALLOCATE", "BIMULT", "NRNLIMS",
    "WRITENS", "BETACOUL", "SAVEHS", "USEHS", "DUMPALL",
    "COPY", "FIT", "DATA", "CHANNEL", "NEWPAGE",
    "BELX", "REALPOTE", "IMAGPOTE", "REALSOPO", "IMAGSOPO",
    "COULOMBP", "WAVEFUNC", "GET", "REALTRPO", "IMAGTRPO",
    "REALTLPO", "IMAGTLPO", "REALTPRP", "IMAGTPRP", "DUMPI4",
    "DUMPHEX", "CHANNELS", "COUPLING", "TRANSIST", "TIMELIMI",
    "DUMP", "CCDUMP", "BETAP", "BETAT", "SIPOTENT",
    "WRITENS8", "WRITENS4", nullptr };

// (input word, internal word) pairs.
const char* const kAlias[] = {
    "W", "VI",
    "VR", "V",  "RR0", "R0",  "AR", "A",  "RR", "R",
    "END", "RETURN",  "QUIT", "RETURN",  "STOP", "RETURN",
    "NAMES", "NSCATALO", "BE2", "BELX", "BE", "BELX",
    "BETANUCL", "BETA", "LMINSUBT", "LMINSUB", "TITLE", "HEADER",
    "GENAUIGK", "ACCURACY", "WINKELMA", "ANGLEMAX",
    "WINKELMI", "ANGLEMIN", "WINKELSC", "ANGLESTE",
    "DWENDPUN", "DWCUTOFF", "PASSENGE", "FITACCUR",
    "PASSENVE", "FITRATIO", "LMAXHINZ", "LMAXADD",
    "LMAXVERM", "LMAXMULT", "LMINVERM", "LMINMULT",
    "LMINABZI", "LMINSUB", "LSCHRITT", "LSTEP", "KNOTEN", "NODES",
    "SCHRITTL", "STEPSIZE", "SCHRITTE", "STEPSPER",
    "SCHREIBS", "WRITESTE", "ELASTISC", "ELASTIC",
    "EINGANG", "INCOMING", "LABWINKE", "LABANGLE",
    "KERNEINZ", "NUCONLY", "AUSGANG", "OUTGOING",
    "WURFGESC", "PROJECTI", "REELLEWE", "REALWAVE",
    "STREUUNG", "SCATTERI", "ZIELSCHE", "TARGET",
    "MITCOULO", "USECOULO", "MITWURFG", "USEPROJE",
    "MITZIELS", "USETARGE", "MITKERNG", "USECORE",
    "ZUTEILEN", "ALLOCATE", "KANAL", "CHANNEL", "BESTIMMU", "DATA",
    "ANPASSEN", "FIT", "UEBERSCH", "HEADER",
    "REAKTION", "REACTION", "VERLASSE", "QUIT",
    "NAMEN", "NSCATALO", "SCHLUESS", "KEYWORDS", "ENDE", "QUIT",
    "PROJEKTI", "PROJECTI", "MITPROJE", "USEPROJE",
    "DRUCKEN", "PRINT", "IMAGHOCH", "IMAGPOWE",
    "REELLEHO", "REALPOWE", "GEBUNDAS", "BOUNDASY",
    "STEUASYM", "SCATASYM", "SUMMEPUN", "SUMPOINT",
    "EINLAGER", "SAVEHS", "GEBRAUCH", "USEHS",
    "DUMP8", "DUMPR8", "NSDUMP", "DUMPR8", "DUMPINTE", "DUMPI4",
    "DUMPOCTA", "DUMPHEX", "DUMPHEXA", "DUMPHEX",
    "DUMP4", "DUMPR4", "BETAPROJ", "BETAP",
    "BETATARG", "BETAT", "MAXITERA", "MAXITER",
    "TRANSITI", "TRANSIST", "TSO", "INTERACT",
    nullptr, nullptr };

bool inList(const char* const* list, const std::string& w) {
    for (int i = 0; list[i]; i++)
        if (w == list[i]) return true;
    return false;
}

bool isSwitch(const std::string& w) {
    for (int i = 0; kSwitch[i].name; i++)
        if (w == kSwitch[i].name) return true;
    return false;
}

bool inAnyTable(const std::string& w) {
    return inList(kFloat, w) || inList(kInteger, w) || inList(kJ, w) ||
           isSwitch(w) || inList(kControl, w);
}

}  // namespace

namespace KeywordTable {

std::string truncate8(const std::string& word) {
    std::string u;
    for (size_t i = 0; i < word.size() && u.size() < 8; i++)
        u += (char)std::toupper((unsigned char)word[i]);
    return u;
}

std::string canonical(const std::string& word) {
    std::string w = truncate8(word);
    // A synonym's internal word is looked up again (ENDE -> QUIT -> RETURN).
    for (int depth = 0; depth < 4 && !inAnyTable(w); depth++) {
        bool found = false;
        for (int i = 0; kAlias[i]; i += 2)
            if (w == kAlias[i]) { w = kAlias[i + 1]; found = true; break; }
        if (!found) break;
    }
    return w;
}

FortranKeywordKind kind(const std::string& canon) {
    if (inList(kFloat, canon))   return FortranKeywordKind::Float;
    if (inList(kInteger, canon)) return FortranKeywordKind::Integer;
    if (inList(kJ, canon))       return FortranKeywordKind::J;
    if (isSwitch(canon))         return FortranKeywordKind::Switch;
    if (inList(kControl, canon)) return FortranKeywordKind::Control;
    return FortranKeywordKind::None;
}

bool switchSetting(const std::string& canon, int& number, int& value) {
    for (int i = 0; kSwitch[i].name; i++) {
        if (canon == kSwitch[i].name) {
            number = kSwitch[i].number;
            value = kSwitch[i].value;
            return true;
        }
    }
    return false;
}

const char* kindName(FortranKeywordKind k) {
    switch (k) {
        case FortranKeywordKind::Float:   return "floating-point";
        case FortranKeywordKind::Integer: return "integer";
        case FortranKeywordKind::J:       return "spin";
        case FortranKeywordKind::Switch:  return "switch";
        case FortranKeywordKind::Control: return "control";
        default:                          return "unknown";
    }
}

}  // namespace KeywordTable

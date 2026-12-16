#include "SeqLib/ReadFilter.h"

#include <cassert>
#include <algorithm>
#include "htslib/khash.h"

//#define QNAME "D0EN0ACXX111207:7:2306:6903:136511"
//#define QFLAG -1

//#define DEBUG_MINI 1

#ifdef QNAME
#define DEBUGIV(msg, read)				\
  if (read.Qname() == QNAME && (read.AlignmentFlag() == QFLAG || QFLAG == -1)) { std::cerr << (msg) << " read " << r << std::endl; }
#else
#define DEBUGIV(msg, read)
#endif

namespace SeqLib {

  namespace Filter {
  // return if this rule accepts all reads
  bool AbstractRule::isEvery() const {
    return read_group.empty() && ins.isEvery() && del.isEvery() && isize.isEvery() && 
      mapq.isEvery() && len.isEvery() && clip.isEvery() && nm.isEvery() && 
      nbases.isEvery() && fr.isEvery() && 
      (subsam_frac >= 1) && xp.isEvery() 
#ifdef HAVE_C11
      && !aho.count
#endif
      ;
  }

bool ReadFilter::isValid(const BamRecord &r, const std::string* trimmed) {

  // empty default is pass
  if (!m_abstract_rules.size())
    return true;

  for (std::vector<AbstractRule>::iterator it = m_abstract_rules.begin(); 
       it != m_abstract_rules.end(); ++it) 
    if (it->isValid(r, trimmed)) {
      ++it->m_count; //update this rule counter
      ++m_count;
       return true; // it is includable in at least one. 
    }
      
  return false;

}

  int FlagRule::parse_json_int(const Json::Value& v) {
    
    if (v.isIntegral())
      return v.asInt();
    throw std::invalid_argument("Failed to parse int tag in JSON");
  }

  bool convert_to_bool(const Json::Value& value, const std::string& name) {

    Json::Value null(Json::nullValue);
    Json::Value v = value.get(name, null);
    if (v != null) {
      if (v.asBool())
	return true;
      else if (!v.asBool())
	return false;
    }

    return false;
    
  }

// check whether a BamAlignment (or optionally it's mate) is overlapping the regions
// contained in these rules
bool ReadFilter::isReadOverlappingRegion(const BamRecord &r) const {

  // if this is a whole genome rule, it overlaps
  if (!m_grv.size()) 
    return true;

  if (m_grv.CountOverlaps(GenomicRegion(r.ChrID(), r.Position(), r.PositionEnd())))
    return true;
  
  if (!m_applies_to_mate)
    return false;

  // No mate, or the mate has no position
  if (r.MateChrID() < 0 || r.MatePosition() < 0)
    return false;

  // The record does not store where the alignment of the mate ends.
  // Take it from the mate CIGAR (MC tag) if there is one. Otherwise assume
  // that the mate aligns over a full read length, but not past the end of
  // the template (TLEN), which keeps soft-clipped mates of short fragments
  // from reaching into regions that they do not align to.
  const int32_t mate_start = r.MatePosition();
  int32_t mate_end = mate_start + std::max(r.Length(), 1);

  std::string mc;
  int32_t mc_ref_len = 0;
  if (r.GetZTag("MC", mc)) {
    int32_t n = 0;
    for (size_t i = 0; i < mc.size(); ++i) {
      const char c = mc[i];
      if (c >= '0' && c <= '9') {
	n = n * 10 + (c - '0');
      } else {
	if (c == 'M' || c == 'D' || c == 'N' || c == '=' || c == 'X')
	  mc_ref_len += n;
	n = 0;
      }
    }
  }

  if (mc_ref_len > 0) {
    mate_end = mate_start + mc_ref_len;
  } else if (r.MateChrID() == r.ChrID() && r.InsertSize() != 0) {
    const int32_t tlen = r.InsertSize() < 0 ? -r.InsertSize() : r.InsertSize();
    const int32_t template_end = std::min(r.Position(), mate_start) + tlen;
    if (template_end > mate_start)
      mate_end = std::min(mate_end, template_end);
  }

  if (m_grv.CountOverlaps(GenomicRegion(r.MateChrID(), mate_start, mate_end)))
    return true;

  return false;
}

// checks which rule a read applies to (using the hiearchy stored in m_regions).
// if a read does not satisfy a rule it is excluded.
  bool ReadFilterCollection::isValid(const BamRecord &r, const std::string* trimmed) {

  ++m_count_seen;

  DEBUGIV(r, "starting RFC isValid")

  if (m_regions.size() == 0)
    return true;

  DEBUGIV(r, "starting RFC isValid with non-empty regions")
  
    bool is_valid = false;
    bool exclude_hit = false;

    for (std::vector<ReadFilter>::iterator it = m_regions.begin(); it != m_regions.end(); ++it) {
      
      // only check read validity if it overlaps region
      if (!it->isReadOverlappingRegion(r)) 
	continue;
    
    // check the region with all its rules
      if (it->isValid(r, trimmed)) {
     
      // if this is excluder region, exclude read
      if (it->excluder)
	exclude_hit = true;
      
      // in case we do fall through, track that we passed here
      is_valid = true;

    }
  }

    // found a hit in a rule
    if (is_valid && !exclude_hit) {
      ++m_count;
      return true;
    }
    
    return false;
}

  void ReadFilter::AddRule(const AbstractRule& ar) {
    m_abstract_rules.push_back(ar);
  }

  // constructor to make a ReadFilterCollection from a rules file.
  // This will reduce each individual BED file and make the 
  // GenomicIntervalTreeMap
  ReadFilterCollection::ReadFilterCollection(const std::string& script, const BamHeader& hdr) : m_count(0), m_count_seen(0) {

    // if is a file, read into a string
    std::ifstream iscript(script.c_str());
    std::stringstream ss;
    std::string tscript = script;
    if (iscript.is_open()) {
      char c = iscript.get();
      while (iscript.good()) {
	ss << c;
	c = iscript.get();
      }
      tscript = ss.str();;
    }

    // set up JsonCPP reader and attempt to parse script
    Json::Value root;
    //warning: 'Reader' is deprecated: Use CharReader and CharReaderBuilder instead

    //new way JSON 1.9.4
    Json::CharReaderBuilder builder;
    const auto rawJsonLength = static_cast<int>(tscript.length());
    const std::unique_ptr<Json::CharReader> reader(builder.newCharReader());
    JSONCPP_STRING err;
    if (!reader->parse(tscript.c_str(), tscript.c_str() + rawJsonLength, &root,
                       &err)) {
      
      if (script.empty()) {
	std::cerr << "JSON script is empty. Setting default to filter all reads" << std::endl;
	return;
      }
      throw std::invalid_argument("ERROR: failed to parse JSON script");
    }
    
    // old way: Json::CharReader reader;
    /*
    Json::Reader reader;
    if ( !reader.parse(tscript, root)) {
      if (script.empty()) {
	std::cerr << "JSON script is empty. Setting default to filter all reads" << std::endl;
	return;
      }
      throw std::invalid_argument("ERROR: failed to parse JSON script");
    }
    */
    Json::Value null(Json::nullValue);
    
    int level = 1;

    // assign the global rule if there is one
    // remove from the rest of the rules
    Json::Value glob = root.get("global", null);
    root.removeMember("global");
    if (!glob.isNull()) 
      rule_all.parseJson(glob);
    
    // iterator over regions
    for (Json::ValueConstIterator regions = root.begin(); regions != root.end(); ++regions) {

      ReadFilter mr;
      
      // a region has to be a JSON object
      if (!regions->isObject())
	throw std::invalid_argument("ERROR: each region of the JSON script must be an object, e.g. {\"\":{\"rules\":[{\"mapq\":30}]}}");

      // warn about keys that are not used (e.g. misspelled)
      {
	static const char* known_region[] = { "region", "pad", "matelink", "matelinked", "exclude", "rules" };
	std::vector<std::string> keys = regions->getMemberNames();
	for (std::vector<std::string>::const_iterator k = keys.begin(); k != keys.end(); ++k) {
	  bool found = false;
	  for (size_t j = 0; j < sizeof(known_region) / sizeof(known_region[0]); ++j)
	    if (*k == known_region[j])
	      found = true;
	  if (!found)
	    std::cerr << "WARNING: ignoring unknown key \"" << *k << "\" in region of JSON" << std::endl;
	}
      }

      // check if mate applies
      mr.m_applies_to_mate = convert_to_bool(*regions, "matelink") || convert_to_bool(*regions, "matelinked");

      // check for region padding
      int pad = regions->get("pad", 0).asInt();
      
      // set the region
      std::string reg;
      Json::Value v  = regions->get("region", null);
      if (v != null) {
	reg = v.asString();
	mr.id = mr.id + reg;
      }
      
      // actually parse the region
      if (reg == "WG" || reg.empty())
	mr.m_grv.clear(); // ensure it is whole-genome
      else {
	GRC regr(reg, hdr);
	// an empty region would silently turn into a whole-genome rule
	if (!regr.size())
	  throw std::invalid_argument("ERROR: no regions could be read from \"" + reg + "\" (given as a region in the JSON script)");
	regr.Pad(pad);
	mr.setRegions(regr);
      }
	// debug mr.setRegionFromFile(reg, hdr);
      
      // check if its excluder region
      mr.excluder = false; // default is no exclude
      v = regions->get("exclude", null);
      if (v != null) {
	mr.excluder = v.asBool();
	if (mr.excluder)
	  mr.id = mr.id + "_exclude";
      }
      
      // set the rules
      v = regions->get("rules", null);
      if (!v.size()) {
	//std::cerr << " !!!! RULES size is zero. !!!! " << std::endl;
	//exit(EXIT_FAILURE);
      }

      // loop through the rules
      for (Json::ValueIterator vv = v.begin(); vv != v.end(); ++vv) {
	if (*vv != null) {
	  AbstractRule ar = rule_all; // always start with the global rule
	  ar.parseJson(*vv);
	  // add the rule to the region
	  mr.m_abstract_rules.push_back(ar);
	}
      }
      
      // check that the regions have at least one rule
      // if it it doesn't, give it the global WG all
      if (!mr.m_abstract_rules.size())
	mr.m_abstract_rules.push_back(rule_all);
      
      mr.id = tostring(level);

      m_regions.push_back(mr);
      
    }
    
    // make sure that there is at least one includer region
    this->CheckHasIncluder();

  }

    void ReadFilterCollection::CheckHasIncluder() {

      // check that there is at least one non-excluder region. 
      // if not, give global includer
      bool has_includer = false;
      for (std::vector<ReadFilter>::const_iterator kk = m_regions.begin(); kk != m_regions.end(); ++kk) 
	if (!kk->excluder)
	  has_includer = true;
      if (!has_includer) {
	ReadFilter mr;
	mr.m_abstract_rules.push_back(rule_all);
	mr.id = "WG_includer";
	m_regions.push_back(mr);
      }

    }
  
  void ReadFilter::setRegions(const GRC& g) {
    m_grv = g;
    m_grv.CreateTreeMap();
  }

  void ReadFilter::addRegions(const GRC& g) {
    m_grv.Concat(g);
    m_grv.MergeOverlappingIntervals();
    m_grv.CreateTreeMap();
  }


  // print the ReadFilterCollection
  std::ostream& operator<<(std::ostream &out, const ReadFilterCollection &mr) {
    
    out << "----------ReadFilterCollection-------------" << std::endl;

    for (std::vector<ReadFilter>::const_iterator it = mr.m_regions.begin(); it != mr.m_regions.end(); ++it) 
      out << *it << std::endl;
    out << "------------------------------------------";
    return out;
    
  }

// print a ReadFilter information
std::ostream& operator<<(std::ostream &out, const ReadFilter &mr) {
  
  std::string file_print = !mr.m_grv.size() ? "WHOLE GENOME" : mr.m_region_file;
  out << (mr.excluder ? "--Exclude Region: " : "--Include Region: ") << file_print;
  if (mr.m_grv.size()) {
    //out << " --Size: " << AddCommas<int>(mr.m_width); 
    out << " Matelink: " << (mr.m_applies_to_mate ? "ON" : "OFF");
    if (mr.m_grv.size() == 1)
      out << " Region : " << mr.m_grv[0] << std::endl;
    else
      out << " " << mr.m_grv.size() << " regions" << std::endl;      
  } else {
    out << std::endl;
  }

  for (std::vector<AbstractRule>::const_iterator it = mr.m_abstract_rules.begin(); it != mr.m_abstract_rules.end(); ++it) 
    out << *it << std::endl;
  return out;
}

  void ReadFilterCollection::AddReadFilter(const ReadFilter& rf) {
    m_regions.push_back(rf);
  }

  ReadFilter::~ReadFilter() {}

  bool Flag::parseJson(const Json::Value& value, const std::string& name) {

    if (value.isMember(name.c_str())) {
      convert_to_bool(value, name) ? setOn() : setOff();
      return true;
    }
    
    return false;

  }

  void FlagRule::parseJson(const Json::Value& value) {

    Json::Value null(Json::nullValue);
    if (value.isMember("allflag"))
      setAllOnFlag(parse_json_int(value.get("allflag", null)));
    if (value.isMember("!allflag"))
      setAllOffFlag(parse_json_int(value.get("!allflag", null)));
    if (value.isMember("anyflag"))
      setAnyOnFlag(parse_json_int(value.get("anyflag", null)));
    if (value.isMember("!anyflag"))
      setAnyOffFlag(parse_json_int(value.get("!anyflag", null)));
    // shorthand: "flag" are the bits that must all be on, "!flag" the bits that must all be off
    if (value.isMember("flag"))
      setAllOnFlag(parse_json_int(value.get("flag", null)));
    if (value.isMember("!flag"))
      setAnyOffFlag(parse_json_int(value.get("!flag", null)));
    
    // have to set the every if find flag so that rule knows it cant skip checking
    if (dup.parseJson(value, "duplicate")) every = false;
    if (supp.parseJson(value, "supplementary")) every = false;
    if (supp.parseJson(value, "supp")) every = false;
    if (qcfail.parseJson(value, "qcfail")) every = false;
    if (hardclip.parseJson(value, "hardclip")) every = false;
    if (paired.parseJson(value, "paired")) every = false;
    if (fwd_strand.parseJson(value, "fwd_strand")) every = false;
    if (rev_strand.parseJson(value, "rev_strand")) every = false;
    if (mate_rev_strand.parseJson(value, "mate_rev")) every = false;
    if (mate_fwd_strand.parseJson(value, "mate_fwd")) every = false;
    if (mate_rev_strand.parseJson(value, "mate_rev_strand")) every = false;
    if (mate_fwd_strand.parseJson(value, "mate_fwd_strand")) every = false;
    if (mate_mapped.parseJson(value, "mate_mapped")) every = false;
    if (mapped.parseJson(value, "mapped")) every = false;
    if (ff.parseJson(value, "ff")) every = false;
    if (fr.parseJson(value, "fr")) every = false;
    if (rf.parseJson(value, "rf")) every = false;
    if (rr.parseJson(value, "rr")) every = false;
    if (ic.parseJson(value, "ic")) every = false;

  }
  
  void Range::parseJson(const Json::Value& value, const std::string& name) {
    Json::Value null(Json::nullValue);
    Json::Value v = value.get(name, null);

    if (v != null) {
      if (v.size() > 2) {
	std::cerr << " ERROR. Not expecting array size " << v.size() << " for Range " << name << std::endl;
      } else {
	m_every = false;
	m_inverted = false;

	if (v.isArray()) {
	  m_min = v[0].asInt();
	  m_max = v[1].asInt();
	} else if (v.isInt()) {
	  m_min = v.asInt();
	  m_max = INT_MAX;
	} else if (v.isBool()) {
	  m_min = v.asBool() ? 1 : INT_MAX; // if true, [1,MAX], if false [MAX,1] (not 1-MAX)
	  m_max = v.asBool() ? INT_MAX : 1;
	} else {
	  throw std::invalid_argument("Unexpected type for range flag: " + name);
	}

	if (m_min > m_max) {
	  m_inverted = true;
	  std::swap(m_min, m_max); // make min always lower
	}
      }
	
    }
  }

  void AbstractRule::parseJson(const Json::Value& value) {

    // parse read group
    const std::string rg = "rg";
    if (value.isMember(rg.c_str())) {
      Json::Value null(Json::nullValue);
      Json::Value v = value.get(rg, null);
      assert(v != null);
      read_group = v.asString();
    }
      
    // set the ID
    std::vector<std::string> mn = value.getMemberNames();
    for (std::vector<std::string>::const_iterator i = mn.begin(); i != mn.end(); ++i)
      id += *i + ";";

    // a misspelled key would otherwise silently be a rule that does nothing
    static const char* known[] = {
      "rg", "isize", "mapq", "length", "len", "clip", "nbases", "ins", "del", "nm", "xp",
      "subsample", "motif", "!motif", "allflag", "!allflag", "anyflag", "!anyflag", "flag", "!flag",
      "duplicate", "supplementary", "supp", "qcfail", "hardclip", "paired",
      "fwd_strand", "rev_strand", "mate_fwd", "mate_rev", "mate_fwd_strand", "mate_rev_strand",
      "mate_mapped", "mapped", "ff", "fr", "rf", "rr", "ic" };
    for (std::vector<std::string>::const_iterator i = mn.begin(); i != mn.end(); ++i) {
      if (*i == "phred") {
	std::cerr << "WARNING: \"phred\" is not applied per rule. Set the base-quality trimming for the whole run instead (variant --min-phred)" << std::endl;
	continue;
      }
      bool found = false;
      for (size_t k = 0; k < sizeof(known) / sizeof(known[0]); ++k)
	if (*i == known[k])
	  found = true;
      if (!found)
	std::cerr << "WARNING: ignoring unknown rule \"" << *i << "\" in JSON" << std::endl;
    }

    // not necessary, not c++98 compatible
    //if (id.length())
    //  id.pop_back();

    // parse the flags
    fr.parseJson(value);
    
    isize.parseJson(value, "isize");
    mapq.parseJson(value, "mapq");
    len.parseJson(value, "length");
    len.parseJson(value, "len");
    clip.parseJson(value, "clip");
    nbases.parseJson(value, "nbases");
    ins.parseJson(value, "ins");
    del.parseJson(value, "del");
    nm.parseJson(value, "nm");
    xp.parseJson(value, "xp");
    
    // parse the subsample data
    parseSubLine(value);

    // parse the motif line
    parseSeqLine(value);
    
  }


    // main function for determining if a read is valid
    bool AbstractRule::isValid(const BamRecord &r, const std::string* trimmed) {
    
      DEBUGIV(r, "starting AR:isValid")

    // check if its keep all or none
    if (isEvery())
      return true;
    
    // check if it is a subsample
    if (subsam_frac < 1) {
      uint32_t k = __ac_Wang_hash(__ac_X31_hash_string(r.QnameChar()) ^ subsam_seed);
      if ((double)(k&0xffffff) / 0x1000000 >= subsam_frac) 
	return false;
    }
    
    // check if is discordant
    bool isize_pass = isize.isValid(r.FullInsertSize());

    DEBUGIV("isize_pass: " + isize_pass, r)
    
    if (!isize_pass) {
      return false;
    }
    
    // check for valid read name 
    if (!read_group.empty()) {
      std::string RG = r.ParseReadGroup();
      if (!RG.empty() && RG != read_group)
	return false;
    }

    // check for valid mapping quality
    if (!mapq.isEvery())
      if (!mapq.isValid(r.MapQuality())) 
	return false;

    DEBUGIV(r, "mapq pass")
    
    // check for valid flags
    if (!fr.isValid(r)) 
      return false;

    DEBUGIV(r, "flag pass")
    
    // check the CIGAR
    if (!ins.isEvery() || !del.isEvery()) {
      if (!ins.isValid(r.MaxInsertionBases()))
	return false;
      if (!del.isValid(r.MaxDeletionBases()))
	return false;
    }

    DEBUGIV(r, "cigar pass")

    // Sequence length from the BAM core struct — no string allocation —
    // unless the caller supplied a quality-trimmed sequence, in which
    // case length / clip / motif are evaluated against the trimmed read.
    const int32_t seq_len = trimmed ? static_cast<int32_t>(trimmed->length()) : r.Length();

#ifdef HAVE_C11
    // Aho-Corasick motif match needs the actual sequence string.
    // An inverted dictionary ("!motif") passes only reads with NO hit.
    if (aho.count) {
      const bool hit = aho.QueryText(trimmed ? *trimmed : r.Sequence()) > 0;
      if (hit == aho.inv)
	return false;
      DEBUGIV(r, "aho pass")
    }
#endif

    // check for valid NM
    if (!nm.isEvery()) {
      int32_t nm_val = 0;
      r.GetIntTag("NM", nm_val);
      if (!nm.isValid(nm_val))
	return false;
      DEBUGIV(r, "NM pass")
    }

    // check the N bases: both the number of N in the sequence, and the
    // largest skipped region (N) of the CIGAR, as for spliced RNA reads
    if (!nbases.isEvery()) {
      if (!nbases.isValid(r.MaxNBases()))
	return false;
      size_t n = r.CountNBases();
      if (!nbases.isValid(n))
	return false;
      DEBUGIV(r, "N bases pass")
    }

    // check for valid length
    if (!len.isValid(seq_len)) {
      return false;
      DEBUGIV(r, "len pass")
    }

    // check for valid clip
    // clipped bases, minus any that were removed by quality trimming
    int new_clipnum = r.NumClip() - (r.Length() - seq_len);
    if (!clip.isValid(new_clipnum)) {
      return false;
      DEBUGIV(r, "clip pass with clip size " + tostring(new_clipnum))
    }

    // check the number of chimeric (split) alignments, as listed in the
    // SA tag (or the XP tag for bwa mem before v0.7.5)
    if (!xp.isEvery()) {
      int xp_count = 0;
      std::string tagval;
      if (r.GetZTag("SA", tagval))
	xp_count += std::count(tagval.begin(), tagval.end(), ';');
      tagval.clear();
      if (r.GetZTag("XP", tagval))
	xp_count += std::count(tagval.begin(), tagval.end(), ';');
      if (!xp.isValid(xp_count))
	return false;
      DEBUGIV(r, "XP pass")
    }

    DEBUGIV(r, "**** READ ACCEPTED IN AR:ISVALID")
    return true;
  }
  
  bool FlagRule::isValid(const BamRecord &r) {
    
    DEBUGIV(r, "flagrule start")

    if (isEvery())
      return true;

    // if have on or off flag, use that
    // 0001100 - all flag
    // 0101000 - flag
    // -------
    // 0001000 - should fail all flag. Should pass any flag
    if (m_all_on_flag && !( (r.AlignmentFlag() & m_all_on_flag)  == m_all_on_flag) ) // if all on, pass
      return false;
    if (m_all_off_flag && ( (r.AlignmentFlag() & m_all_off_flag) == m_all_off_flag) ) // if all on, fail
      return false;

    // if have on or off flag, use that
    if (m_any_on_flag && !(r.AlignmentFlag() & m_any_on_flag) ) // if ANY on, pass
      return false;
    if (m_any_off_flag && (r.AlignmentFlag() & m_any_off_flag)) // if ANY on, fail
      return false;

    DEBUGIV(r, "FlagRule::isValid checking named flags")

    if (!dup.isNA()) 
      if ((dup.isOff() && r.DuplicateFlag()) || (dup.isOn() && !r.DuplicateFlag()))
      return false;
  // "supplementary" is any alignment that is not the primary one
  if (!supp.isNA()) {
    const bool nonprimary = r.SecondaryFlag() || r.SupplementaryFlag();
    if ((supp.isOff() && nonprimary) || (supp.isOn() && !nonprimary))
      return false;
  }
  if (!paired.isNA())
    if ((paired.isOff() && r.PairedFlag()) || (paired.isOn() && !r.PairedFlag()))
      return false;
  // strand of the read
  if (!fwd_strand.isNA())
    if ((fwd_strand.isOff() && !r.ReverseFlag()) || (fwd_strand.isOn() && r.ReverseFlag()))
      return false;
  if (!rev_strand.isNA())
    if ((rev_strand.isOff() && r.ReverseFlag()) || (rev_strand.isOn() && !r.ReverseFlag()))
      return false;
  // strand of the mate
  if (!mate_fwd_strand.isNA())
    if ((mate_fwd_strand.isOff() && !r.MateReverseFlag()) || (mate_fwd_strand.isOn() && r.MateReverseFlag()))
      return false;
  if (!mate_rev_strand.isNA())
    if ((mate_rev_strand.isOff() && r.MateReverseFlag()) || (mate_rev_strand.isOn() && !r.MateReverseFlag()))
      return false;
  if (!qcfail.isNA())
    if ((qcfail.isOff() && r.QCFailFlag()) || (qcfail.isOn() && !r.QCFailFlag()))
      return false;
  if (!mapped.isNA())
    if ( (mapped.isOff() && r.MappedFlag()) || (mapped.isOn() && !r.MappedFlag()))
      return false;
  if (!mate_mapped.isNA())
    if ( (mate_mapped.isOff() && r.MateMappedFlag()) || (mate_mapped.isOn() && !r.MateMappedFlag()) )
      return false;

  // check for hard clips
  if (!hardclip.isNA())  {// check that we want to chuck hard clip
    if (r.CigarSize() > 1) {
      bool ishclipped = r.NumHardClip() > 0;
      if ( (ishclipped && hardclip.isOff()) || (!ishclipped && hardclip.isOn()) )
	return false;
    }
  }

  // check for orientation
  // check first if we need to even look for orientation
  bool ocheck = !ff.isNA() || !fr.isNA() || !rf.isNA() || !rr.isNA() || !ic.isNA();

  // now its an orientation pair check. If not both mapped, chuck
  if (!r.PairMappedFlag() && ocheck)
    return false;

  if ( ocheck ) {

    //    bool first = r.Position() < r.MatePosition();
    //bool bfr = (first && (!r.ReverseFlag() && r.MateReverseFlag())) || (!first &&  r.ReverseFlag() && !r.MateReverseFlag());
    //bool brr = r.ReverseFlag() && r.MateReverseFlag();
    //bool brf = (first &&  (r.ReverseFlag() && !r.MateReverseFlag())) || (!first && !r.ReverseFlag() &&  r.MateReverseFlag());
    //bool bff = !r.ReverseFlag() && !r.MateReverseFlag();
      
    bool bic = r.Interchromosomal();

    Orientation PO = r.PairOrientation();

    // its FR and it CANT be FR (off) or its !FR and it MUST be FR (ON)
    // orienation not defined for inter-chrom, so exclude these with !ic
    if (!bic) { // PROCEED IF INTRA-CHROMOSOMAL
      //if ( (bfr && fr.isOff()) || (!bfr && fr.isOn())) 
      if ( (PO == Orientation::FR && fr.isOff()) || (PO != Orientation::FR && fr.isOn())) 
	return false;
      //if ( (brr && rr.isOff()) || (!brr && rr.isOn())) 
      if ( (PO == Orientation::RR && rr.isOff()) || (PO != Orientation::RR && rr.isOn())) 
	return false;
      //if ( (brf && rf.isOff()) || (!brf && rf.isOn())) 
      if ( (PO == Orientation::RF && rf.isOff()) || (PO != Orientation::RF&& rf.isOn())) 
	return false;
      //if ( (bff && ff.isOff()) || (!bff && ff.isOn())) 
      if ( (PO == Orientation::FF && ff.isOff()) || (PO != Orientation::FF && ff.isOn())) 
	return false;
    }
    if ( (bic && ic.isOff()) || (!bic && ic.isOn()))
      return false;
      
  }

  return true;
  
}

// define how to print
std::ostream& operator<<(std::ostream &out, const AbstractRule &ar) {

  out << "  Rule: ";
  if (ar.isEvery()) {
    out << "  ALL";
  } else {
    if (!ar.read_group.empty())
      out << "Read Group: " << ar.read_group << " -- ";
    if (!ar.isize.isEvery())
      out << "isize:" << ar.isize << " -- " ;
    if (!ar.mapq.isEvery())
      out << "mapq:" << ar.mapq << " -- " ;
    if (!ar.len.isEvery())
      out << "length:" << ar.len << " -- ";
    if (!ar.clip.isEvery())
      out << "clip:" << ar.clip << " -- ";
    if (!ar.nm.isEvery())
      out << "nm:" << ar.nm << " -- ";
    if (!ar.xp.isEvery())
      out << "xp:" << ar.xp << " -- ";
    if (!ar.nbases.isEvery())
      out << "nbases:" << ar.nbases << " -- ";
    if (!ar.ins.isEvery())
      out << "ins:" << ar.ins << " -- ";
    if (!ar.del.isEvery())
      out << "del:" << ar.del << " -- ";
    if (ar.subsam_frac < 1)
      out << "sub:" << ar.subsam_frac << " -- ";
#ifdef HAVE_C11
    if (ar.aho.count)
      out << "motif: " << ar.aho.file << " -- ";
#endif
    out << ar.fr;
  }
  return out;
}

// define how to print
std::ostream& operator<<(std::ostream &out, const FlagRule &fr) {

  if (fr.isEvery()) {
    out << "Flag: ALL";
    return out;
  } 

  std::string keep = "Flag ON: ";
  std::string remo = "Flag OFF: ";

  if (fr.m_all_on_flag)
    keep += "[(all)" + tostring(fr.m_all_on_flag) + "],";
  if (fr.m_all_off_flag)
    remo += "[(all)" + tostring(fr.m_all_off_flag) + "],";

  if (fr.m_any_on_flag)
    keep += "[(any)" + tostring(fr.m_any_on_flag) + "],";
  if (fr.m_any_off_flag)
    remo += "[(any)" + tostring(fr.m_any_off_flag) + "],";

  if (fr.dup.isOff())
    remo += "duplicate,";
  if (fr.dup.isOn())
    keep += "duplicate,";

  if (fr.supp.isOff())
    remo += "supplementary,";
  if (fr.supp.isOn())
    keep += "supplementary,";

  if (fr.qcfail.isOff())
    remo += "qcfail,";
  if (fr.qcfail.isOn())
    keep += "qcfail,";

  if (fr.hardclip.isOff())
    remo += "hardclip,";
  if (fr.hardclip.isOn())
    keep += "hardclip,";

  if (fr.paired.isOff())
    remo += "paired,";
  if (fr.paired.isOn())
    keep += "paired,";



  if (fr.ic.isOff())
    remo += "ic,";
  if (fr.ic.isOn())
    keep += "ic,";

  if (fr.ff.isOff())
    remo += "ff,";
  if (fr.ff.isOn())
    keep += "ff,";

  if (fr.fr.isOff())
    remo += "fr,";
  if (fr.fr.isOn())
    keep += "fr,";

  if (fr.rr.isOff())
    remo += "rr,";
  if (fr.rr.isOn())
    keep += "rr,";

  if (fr.rf.isOff())
    remo += "rf,";
  if (fr.rf.isOn())
    keep += "rf,";

  if (fr.mapped.isOff())
    remo += "mapped,";
  if (fr.mapped.isOn())
    keep += "mapped,";

  if (fr.mate_mapped.isOff())
    remo += "mate_mapped,";
  if (fr.mate_mapped.isOn())
    keep += "mate_mapped,";

  keep = keep.length() > 10 ? keep.substr(0, keep.length() - 1) : ""; // remove trailing comment
  remo = remo.length() > 10 ? remo.substr(0, remo.length() - 1) : ""; // remove trailing comment
  
  if (!keep.empty() && !remo.empty())
    out << keep << " -- " << remo;
  else if (!keep.empty())
    out << keep;
  else
    out << remo;

  return out;
}

// define how to print
std::ostream& operator<<(std::ostream &out, const Range &r) {
  if (r.isEvery())
    out << "ALL";
  else
    out << (r.m_inverted ? "NOT " : "") << "[" << r.m_min << "," << (r.m_max == INT_MAX ? "MAX" : tostring(r.m_max))  << "]";
  return out;
}

  void AbstractRule::parseSeqLine(const Json::Value& value) {
    
#ifdef HAVE_C11
    bool i = false; // invert motif?
#endif
    std::string motif_file;
    Json::Value null(Json::nullValue);
    if (value.get("motif", null) != null) 
      motif_file = value.get("motif", null).asString();
    else if (value.get("!motif", null) != null) {
      motif_file = value.get("!motif", null).asString();
#ifdef HAVE_C11
      i = true;
#endif
    }
    else
      return;
#ifdef HAVE_C11
    addMotifRule(motif_file, i);
#else
    if (!motif_file.empty())
      std::cerr << "WARNING: Need to compile with C++11 for Aho-Corasick matching" << std::endl;
#endif

  return;

  }

#ifdef HAVE_C11
  void AbstractRule::addMotifRule(const std::string& f, bool inverted) {
    std::cerr << "...making the AhoCorasick trie from " << f << std::endl;
    aho.TrieFromFile(f);
    std::cerr << "...finished making AhoCorasick trie with " << AddCommas(aho.count) << " motifs" << std::endl;
    aho.inv = inverted;
  }

  void AhoCorasick::TrieFromFile(const std::string& f) {

    file = f;

    // open the sequence file
    std::ifstream iss(f.c_str());
    if (!iss || !read_access_test(f)) 
      throw std::runtime_error("AhoCorasick::TrieFromFile - Cannot read file: " + f);
    
    // make the Aho-Corasick trie
    std::string pat;
    while (getline(iss, pat, '\n')) {
      ++count;
      AddMotif(pat);
    }
  }
#endif
  
  void AbstractRule::parseSubLine(const Json::Value& value) {
    Json::Value null(Json::nullValue);
    if (value.get("subsample", null) != null) 
      subsam_frac = value.get("subsample", null).asDouble();
  }
  
GRC ReadFilterCollection::getAllRegions() const
{
  GRC out;

  for (std::vector<ReadFilter>::const_iterator i = m_regions.begin(); i != m_regions.end(); ++i)
    out.Concat(i->m_grv);

  return out;
}
    
#ifdef HAVE_C11
    int AhoCorasick::QueryText(const std::string& t) const {
      auto matches = aho_trie->parse_text(t);
      return matches.size();
      return 0;
    }
#endif

  }
}

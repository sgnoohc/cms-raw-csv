// The unpacked readout of CMS events from Run 1 (2012 RAW data, CMSSW_5_3_X) as CSV files, one per subsystem: each
// row is one channel that was read out, with its address, its raw values (every time sample, with its time relative
// to the triggered collision) and the global position of the channel in cm. Plus the raw bytes of every FED. For each file, extent/<same name> gives the outline of every
// channel, row by row: the four corners of its sensitive area. Also inventory/: every readout element of the
// detector, read out or not. Runs after RawToDigi; writes every event it sees, each into its own directory
// <dir>/run<run>_evt<event>/.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <boost/filesystem.hpp>
#include <boost/optional.hpp>

#include "FWCore/Framework/interface/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/Common/interface/DetSetVector.h"
#include "DataFormats/FEDRawData/interface/FEDRawDataCollection.h"
#include "DataFormats/FEDRawData/interface/FEDNumbering.h"
#include "DataFormats/SiPixelDigi/interface/PixelDigi.h"
#include "DataFormats/SiStripDigi/interface/SiStripDigi.h"
#include "DataFormats/SiPixelDetId/interface/PXBDetId.h"
#include "DataFormats/SiPixelDetId/interface/PXFDetId.h"
#include "DataFormats/SiStripDetId/interface/SiStripDetId.h"
#include "DataFormats/SiStripDetId/interface/TIBDetId.h"
#include "DataFormats/SiStripDetId/interface/TIDDetId.h"
#include "DataFormats/SiStripDetId/interface/TOBDetId.h"
#include "DataFormats/SiStripDetId/interface/TECDetId.h"
#include "DataFormats/EcalDigi/interface/EcalDigiCollections.h"
#include "DataFormats/EcalDetId/interface/EBDetId.h"
#include "DataFormats/EcalDetId/interface/EEDetId.h"
#include "DataFormats/EcalDetId/interface/ESDetId.h"
#include "DataFormats/HcalDigi/interface/HcalDigiCollections.h"
#include "DataFormats/HcalDetId/interface/HcalDetId.h"
#include "DataFormats/DTDigi/interface/DTDigiCollection.h"
#include "DataFormats/CSCDigi/interface/CSCStripDigiCollection.h"
#include "DataFormats/CSCDigi/interface/CSCWireDigiCollection.h"
#include "DataFormats/CSCDigi/interface/CSCComparatorDigiCollection.h"
#include "DataFormats/RPCDigi/interface/RPCDigiCollection.h"
#include "Geometry/TrackerGeometryBuilder/interface/TrackerGeometry.h"
#include "Geometry/TrackerGeometryBuilder/interface/PixelGeomDetUnit.h"
#include "Geometry/TrackerGeometryBuilder/interface/StripGeomDetUnit.h"
#include "Geometry/CommonTopologies/interface/PixelTopology.h"
#include "Geometry/CommonTopologies/interface/StripTopology.h"
#include "Geometry/CaloGeometry/interface/CaloGeometry.h"
#include "Geometry/CaloGeometry/interface/CaloCellGeometry.h"
#include "Geometry/DTGeometry/interface/DTGeometry.h"
#include "Geometry/CSCGeometry/interface/CSCGeometry.h"
#include "Geometry/RPCGeometry/interface/RPCGeometry.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "Geometry/Records/interface/CaloGeometryRecord.h"
#include "Geometry/Records/interface/MuonGeometryRecord.h"

namespace {
  // the outline of a channel: the four corners of its sensitive area, in order around its edge
  typedef boost::optional<std::array<GlobalPoint, 4> > Box;
  template <class D>
  Box quad(const D& det, const LocalPoint& a, const LocalPoint& b, const LocalPoint& c, const LocalPoint& d) {
    std::array<GlobalPoint, 4> q = {{det.toGlobal(a), det.toGlobal(b), det.toGlobal(c), det.toGlobal(d)}};
    return q;
  }
  // strip positions s0 to s1 (in strip units from the edge of the strip plane) over the whole strip length
  template <class D, class T>
  Box strips(const D& det, const T& tp, float s0, float s1) {
    return quad(det, tp.localPosition(MeasurementPoint(s0, -0.5)), tp.localPosition(MeasurementPoint(s1, -0.5)),
                tp.localPosition(MeasurementPoint(s1, 0.5)), tp.localPosition(MeasurementPoint(s0, 0.5)));
  }
  // a calorimeter cell's face toward the interaction point: of its two faces (corners 0-3 and 4-7), the one nearer
  // the origin, with its corners put in order around its centre
  struct AroundCentre {
    GlobalPoint c;
    GlobalVector e1, e2;
    bool operator()(const GlobalPoint& a, const GlobalPoint& b) const {
      return std::atan2((a - c).dot(e2), (a - c).dot(e1)) < std::atan2((b - c).dot(e2), (b - c).dot(e1));
    }
  };
  Box face(const CaloCellGeometry* cell) {
    if (!cell) return Box();
    const CaloCellGeometry::CornersVec& cv = cell->getCorners();
    double d[2] = {0, 0};
    for (int i = 0; i < 8; ++i) d[i / 4] += cv[i].mag();
    const int o = d[1] < d[0] ? 4 : 0;
    std::array<GlobalPoint, 4> f = {{cv[o], cv[o + 1], cv[o + 2], cv[o + 3]}};
    AroundCentre s;
    s.c = GlobalPoint((f[0].x() + f[1].x() + f[2].x() + f[3].x()) / 4, (f[0].y() + f[1].y() + f[2].y() + f[3].y()) / 4,
                      (f[0].z() + f[1].z() + f[2].z() + f[3].z()) / 4);
    s.e1 = (f[0] - s.c).unit();
    s.e2 = GlobalVector(s.c.x(), s.c.y(), s.c.z()).unit().cross(s.e1);
    std::sort(f.begin(), f.end(), s);
    return f;
  }
  // a CSV file that opens with '#' lines describing it and its columns (pandas: read_csv(path, comment='#')), and its
  // companion extent/<name> with the outline of each row's channel. xyz() ends a row: the global point in cm (or three
  // empty fields when there is none) and the outline (or twelve empty fields)
  struct Csv {
    std::ofstream o, e;
    Csv(const std::string& dir, const std::string& name, const std::string& head, const std::vector<std::string>& notes,
        const std::string& outline)
        : o((dir + "/" + name).c_str()), e((dir + "/extent/" + name).c_str()) {
      for (size_t i = 0; i < notes.size(); ++i) o << "# " << notes[i] << '\n';
      o << std::fixed << std::setprecision(2) << head << '\n';
      e << "# " << notes[0] << '\n'
        << "# The outline of each channel in ../" << name << ": one row per row of that file and in the same order.\n"
        << "# " << outline << '\n'
        << "# x0_cm ... z3_cm: its four corners in global CMS coordinates in cm (x toward the LHC centre; y up; z along the beam) in order around its edge\n";
      e << std::fixed << std::setprecision(4) << "x0_cm,y0_cm,z0_cm,x1_cm,y1_cm,z1_cm,x2_cm,y2_cm,z2_cm,x3_cm,y3_cm,z3_cm\n";
    }
    template <class T>
    Csv& operator<<(const T& x) { o << x << ','; return *this; }
    void xyz(const GlobalPoint* g, const Box& b) {
      if (g) o << g->x() << ',' << g->y() << ',' << g->z() << '\n';
      else o << ",,\n";
      if (b)
        for (int i = 0; i < 4; ++i) e << (*b)[i].x() << ',' << (*b)[i].y() << ',' << (*b)[i].z() << (i < 3 ? ',' : '\n');
      else e << ",,,,,,,,,,,\n";
    }
  };
  std::string cols(const char* name, int n) {
    std::string s;
    for (int i = 0; i < n; ++i) s += std::string(name) + std::to_string(i) + ',';
    return s;
  }
  // time0_ns, time1_ns, ...: the time of each sample relative to the triggered collision
  std::string tcols(int n) {
    std::string s;
    for (int i = 0; i < n; ++i) s += "time" + std::to_string(i) + "_ns,";
    return s;
  }
  // where signals from the triggered collision land: the sample (or 25 ns time bin) where large pulses peak, the same in
  // the 2012 and 2024 CMS Open Data. HCAL names it per channel (soi)
  const int kEcalColl = 5, kEsColl = 1, kCscStripColl = 4, kCscWireColl = 8, kCscCompColl = 7;
  // a plain CSV with '#' lines on top, for the channel inventory
  struct Inv {
    std::ofstream o;
    Inv(const std::string& path, const std::vector<std::string>& notes, const std::string& head) : o(path.c_str()) {
      for (size_t i = 0; i < notes.size(); ++i) o << "# " << notes[i] << '\n';
      o << std::fixed << std::setprecision(3) << head << '\n';
    }
    template <class T>
    Inv& operator<<(const T& x) { o << x << ','; return *this; }
    Inv& p(const GlobalPoint& g) { o << g.x() << ',' << g.y() << ',' << g.z() << ','; return *this; }
    Inv& v(const GlobalVector& g) { o << g.x() << ',' << g.y() << ',' << g.z() << ','; return *this; }
    void end() { o.seekp(-1, std::ios_base::cur); o << '\n'; }
  };
  std::vector<std::string> notes(const std::string* b, const std::string* e) { return std::vector<std::string>(b, e); }
  const char* fedSystem(int id) {
    struct Range { const char* n; int a, b; };
    static const Range R[] = {
        {"pixel", FEDNumbering::MINSiPixelFEDID, FEDNumbering::MAXSiPixelFEDID},
        {"strip", FEDNumbering::MINSiStripFEDID, FEDNumbering::MAXSiStripFEDID},
        {"ecal_preshower", FEDNumbering::MINPreShowerFEDID, FEDNumbering::MAXPreShowerFEDID},
        {"ecal", FEDNumbering::MINECALFEDID, FEDNumbering::MAXECALFEDID},
        {"castor", FEDNumbering::MINCASTORFEDID, FEDNumbering::MAXCASTORFEDID},
        {"hcal", FEDNumbering::MINHCALFEDID, FEDNumbering::MAXHCALFEDID},
        {"lumi_scalers", FEDNumbering::MINLUMISCALERSFEDID, FEDNumbering::MAXLUMISCALERSFEDID},
        {"csc", FEDNumbering::MINCSCFEDID, FEDNumbering::MAXCSCFEDID},
        {"dt", FEDNumbering::MINDTFEDID, FEDNumbering::MAXDTFEDID},
        {"rpc", FEDNumbering::MINRPCFEDID, FEDNumbering::MAXRPCFEDID},
        {"l1_trigger", FEDNumbering::MINTriggerGCTFEDID, FEDNumbering::MAXTriggerGCTFEDID},
        {"l1_trigger", FEDNumbering::MINCSCTFFEDID, FEDNumbering::MAXCSCTFFEDID},
        {"l1_trigger", FEDNumbering::MINDTTFFEDID, FEDNumbering::MAXDTTFFEDID},
        {"l1_trigger", FEDNumbering::MINTriggerGTPFEDID, FEDNumbering::MAXTriggerLTCFEDID},
        {"l1_trigger", FEDNumbering::MINCSCTFSPFEDID, FEDNumbering::MAXCSCTFSPFEDID},
        {"csc", FEDNumbering::MINCSCDDUFEDID, FEDNumbering::MAXCSCDDUFEDID},
        {"csc", FEDNumbering::MINCSCContingencyFEDID, FEDNumbering::MAXCSCContingencyFEDID},
        {"daq_metadata", FEDNumbering::MINDAQeFEDFEDID, FEDNumbering::MAXFEDID}};
    for (size_t i = 0; i < sizeof R / sizeof R[0]; ++i)
      if (R[i].a <= id && id <= R[i].b) return R[i].n;
    return "other";
  }
  // tracker addresses (CMSSW_5_3 has no TrackerTopology): barrel layer or endcap disk, and the side of an endcap
  unsigned layerOf(const DetId& id) {
    switch (id.subdetId()) {
      case 1: return PXBDetId(id).layer();
      case 2: return PXFDetId(id).disk();
      case 3: return TIBDetId(id).layer();
      case 4: return TIDDetId(id).wheel();
      case 5: return TOBDetId(id).layer();
      case 6: return TECDetId(id).wheel();
    }
    return 0;
  }
  // the largest number of time samples in a collection of frames, for the column count
  template <class C>
  int maxSamples(const C& c) {
    int n = 0;
    for (typename C::const_iterator it = c.begin(); it != c.end(); ++it) n = std::max(n, int(it->size()));  // samples per frame
    return n;
  }
}  // namespace

class EventCsvDumper : public edm::EDAnalyzer {
public:
  explicit EventCsvDumper(const edm::ParameterSet& c)
      : dir_(c.getParameter<std::string>("dir")), raw_(c.getParameter<edm::InputTag>("raw")) {}

  void analyze(const edm::Event& e, const edm::EventSetup& es) {
    const std::string dir = dir_ + "/run" + std::to_string(e.id().run()) + "_evt" + std::to_string(e.id().event());
    boost::filesystem::create_directories(dir + "/extent");
    edm::ESHandle<TrackerGeometry> tkH;
    es.get<TrackerDigiGeometryRecord>().get(tkH);
    const TrackerGeometry& tk = *tkH;
    edm::ESHandle<CaloGeometry> cgH;
    es.get<CaloGeometryRecord>().get(cgH);
    const CaloGeometry& cg = *cgH;
    // the first comment line of every file, and the last one, which explains x_cm,y_cm,z_cm
    const std::string evt = "CMS run " + std::to_string(e.id().run()) + " lumi section " +
                            std::to_string(e.luminosityBlock()) + " event " + std::to_string(e.id().event()) +
                            ". Raw readout from the RAW data tier unpacked by CMSSW RawToDigi (CMSSW_5_3); values are raw codes before any calibration.";
    const std::string posHead = "x_cm y_cm z_cm: ";
    const std::string posTail = " in global CMS coordinates in cm (x toward the LHC centre; y up; z along the beam)";

    {  // tracker: one row per pixel or strip above threshold
      const std::string n[] = {evt, "Silicon pixel tracker (2012: three barrel layers and two disks on each side). One row per pixel read out (above the zero-suppression threshold).",
                               "part: BPix = barrel pixel; FPix = forward pixel disks",
                               "layer: BPix layer 1-3 (r = 4.4/7.3/10.2 cm) or FPix disk 1-2 (the sign of z gives the side)",
                               "detid: CMSSW DetId of the sensor module (32-bit integer)",
                               "row: pixel row in the module (0-159, or 0-79 in half modules; 100 um pitch)",
                               "col: pixel column in the module (up to 0-415; 150 um pitch)",
                               "adc: collected charge as an 8-bit code (0-255). One number per pixel; no time samples",
                               posHead + "centre of the pixel" + posTail};
      Csv p(dir, "pixel.csv", "part,layer,detid,row,col,adc,x_cm,y_cm,z_cm", notes(n, n + 9),
            "Pixel: the pixel cell (100 x 150 um; the pixels at the edges of a readout chip are larger).");
      edm::Handle<edm::DetSetVector<PixelDigi> > pix;
      e.getByLabel("siPixelDigis", pix);
      for (edm::DetSetVector<PixelDigi>::const_iterator ds = pix->begin(); ds != pix->end(); ++ds) {
        const DetId id(ds->detId());
        const PixelGeomDetUnit* du = dynamic_cast<const PixelGeomDetUnit*>(tk.idToDetUnit(id));
        for (edm::DetSet<PixelDigi>::const_iterator d = ds->begin(); d != ds->end(); ++d) {
          p << (id.subdetId() == 1 ? "BPix" : "FPix") << layerOf(id) << id.rawId() << d->row() << d->column() << d->adc();
          GlobalPoint g;
          Box ol;
          if (du) {
            const PixelTopology& tp = du->specificTopology();
            g = du->surface().toGlobal(tp.localPosition(MeasurementPoint(d->row() + 0.5, d->column() + 0.5)));
            const float r = d->row(), c = d->column();
            ol = quad(*du, tp.localPosition(MeasurementPoint(r, c)), tp.localPosition(MeasurementPoint(r + 1, c)),
                      tp.localPosition(MeasurementPoint(r + 1, c + 1)), tp.localPosition(MeasurementPoint(r, c + 1)));
          }
          p.xyz(du ? &g : 0, ol);
        }
      }
      const std::string m[] = {evt, "Silicon strip tracker. One row per strip read out (zero-suppressed by the readout boards).",
                               "part: TIB/TOB = inner/outer barrel; TID = inner disks; TEC = endcaps",
                               "layer: barrel layer (TIB 1-4; TOB 1-6) or disk (TID 1-3; TEC 1-9)",
                               "stereo: 1 = the stereo sensor of a double-sided module (rotated by 100 mrad); 0 otherwise",
                               "detid: CMSSW DetId of the sensor (32-bit integer)",
                               "strip: strip number in the sensor (0-511 or 0-767)",
                               "adc: charge code. 0-253 linear; 254 = 254 to 1022; 255 = saturated. One number per strip; no time samples",
                               posHead + "middle of the strip" + posTail};
      Csv s(dir, "strip.csv", "part,layer,stereo,detid,strip,adc,x_cm,y_cm,z_cm", notes(m, m + 9),
            "Strip: the strip over its whole length and one pitch wide (a strip measures one coordinate only).");
      const char* part[] = {"", "", "", "TIB", "TID", "TOB", "TEC"};
      edm::Handle<edm::DetSetVector<SiStripDigi> > str;
      e.getByLabel(edm::InputTag("siStripDigis", "ZeroSuppressed"), str);
      for (edm::DetSetVector<SiStripDigi>::const_iterator ds = str->begin(); ds != str->end(); ++ds) {
        const DetId id(ds->detId());
        const StripGeomDetUnit* du = dynamic_cast<const StripGeomDetUnit*>(tk.idToDetUnit(id));
        for (edm::DetSet<SiStripDigi>::const_iterator d = ds->begin(); d != ds->end(); ++d) {
          s << part[id.subdetId()] << layerOf(id) << int(SiStripDetId(id).stereo() != 0) << id.rawId() << d->strip() << d->adc();
          GlobalPoint g;
          if (du) g = du->surface().toGlobal(du->specificTopology().localPosition(d->strip() + 0.5));
          s.xyz(du ? &g : 0, du ? strips(*du, du->specificTopology(), d->strip(), d->strip() + 1) : Box());
        }
      }
    }
    const std::string facing = "the face of the cell toward the interaction point.";
    {  // ECAL: 10 samples of (12-bit ADC, gain); the gain is written as the factor 12, 6 or 1
      const int gain[] = {0, 12, 6, 1};
      const std::string sr = "One row per crystal read out. Selective readout keeps whole regions around energy deposits so many rows are pedestal only.";
      const std::string adc = "adc0-adc9: 10 time samples 25 ns apart; 12-bit ADC (0-4095). The pedestal is about 200 at gain 12; an in-time pulse peaks near sample 5";
      const std::string gn = "gain0-gain9: gain of each sample: 12 (normal) or 6 or 1 (large signals). The amplitude is roughly (adc - pedestal) x 12/gain; the pedestal differs per gain";
      const std::string tm = "time0_ns-time9_ns: time of each sample relative to the triggered collision, (k - 5) x 25 ns. Its pulse peaks at adc5 (time5_ns = 0); the other samples hold the pulse's rise and fall and other bunch crossings";
      const std::string nb[] = {evt, "ECAL barrel (lead tungstate crystals). " + sr, "ieta: crystal index in eta (-85 to -1 and 1 to 85)",
                                "iphi: crystal index in phi (1-360)", adc, gn, tm, posHead + "centre of the crystal's front face" + posTail};
      Csv b(dir, "ecal_barrel.csv", "ieta,iphi," + cols("adc", 10) + cols("gain", 10) + tcols(10) + "x_cm,y_cm,z_cm", notes(nb, nb + 8),
            "Crystal: " + facing);
      edm::Handle<EBDigiCollection> eb;
      e.getByLabel(edm::InputTag("ecalDigis", "ebDigis"), eb);
      for (size_t i = 0; i < eb->size(); ++i) {
        const EcalDataFrame df((*eb)[i]);
        const EBDetId id(df.id());
        b << id.ieta() << id.iphi();
        for (int k = 0; k < 10; ++k) b << (k < df.size() ? df.sample(k).adc() : 0);
        for (int k = 0; k < 10; ++k) b << (k < df.size() ? gain[df.sample(k).gainId()] : 0);
        for (int k = 0; k < 10; ++k) b << (k - kEcalColl) * 25;
        const CaloCellGeometry* cell = cg.getGeometry(id);
        const GlobalPoint g = cell ? cell->getPosition() : GlobalPoint();
        b.xyz(cell ? &g : 0, face(cell));
      }
      const std::string ne[] = {evt, "ECAL endcaps (lead tungstate crystals). " + sr, "zside: -1/+1 = endcap at negative/positive z",
                                "ix iy: crystal position on the endcap's x-y grid (1-100 each)", adc, gn, tm, posHead + "centre of the crystal's front face" + posTail};
      Csv n(dir, "ecal_endcap.csv", "zside,ix,iy," + cols("adc", 10) + cols("gain", 10) + tcols(10) + "x_cm,y_cm,z_cm", notes(ne, ne + 8),
            "Crystal: " + facing);
      edm::Handle<EEDigiCollection> ee;
      e.getByLabel(edm::InputTag("ecalDigis", "eeDigis"), ee);
      for (size_t i = 0; i < ee->size(); ++i) {
        const EcalDataFrame df((*ee)[i]);
        const EEDetId id(df.id());
        n << id.zside() << id.ix() << id.iy();
        for (int k = 0; k < 10; ++k) n << (k < df.size() ? df.sample(k).adc() : 0);
        for (int k = 0; k < 10; ++k) n << (k < df.size() ? gain[df.sample(k).gainId()] : 0);
        for (int k = 0; k < 10; ++k) n << (k - kEcalColl) * 25;
        const CaloCellGeometry* cell = cg.getGeometry(id);
        const GlobalPoint g = cell ? cell->getPosition() : GlobalPoint();
        n.xyz(cell ? &g : 0, face(cell));
      }
      edm::Handle<ESDigiCollection> esd;
      e.getByLabel("ecalPreshowerDigis", esd);
      const int ns = maxSamples(*esd);
      const std::string np[] = {evt, "ECAL preshower (silicon strip sensors in front of the ECAL endcaps). One row per strip read out (zero-suppressed).",
                                "zside: -1/+1 = negative/positive z",
                                "plane: 1 = front plane; 2 = rear plane (its strips are perpendicular to those of plane 1)",
                                "six siy: sensor position on the x-y grid (1-40 each)", "strip: strip number in the sensor (1-32)",
                                "adc0-adc" + std::to_string(ns - 1) + ": " + std::to_string(ns) + " time samples 25 ns apart. Pedestal-subtracted so values can be negative",
                                "time0_ns-time" + std::to_string(ns - 1) + "_ns: time of each sample relative to the triggered collision, (k - 1) x 25 ns. Its pulse peaks at adc1",
                                posHead + "centre of the strip" + posTail};
      Csv p(dir, "ecal_preshower.csv", "zside,plane,six,siy,strip," + cols("adc", ns) + tcols(ns) + "x_cm,y_cm,z_cm", notes(np, np + 9),
            "Strip: the 1.9 mm x 6.1 cm silicon strip; " + facing);
      for (size_t i = 0; i < esd->size(); ++i) {
        const ESDataFrame df((*esd)[i]);
        const ESDetId id(df.id());
        p << id.zside() << id.plane() << id.six() << id.siy() << id.strip();
        for (int k = 0; k < ns; ++k) p << (k < df.size() ? df.sample(k).adc() : 0);
        for (int k = 0; k < ns; ++k) p << (k - kEsColl) * 25;
        const CaloCellGeometry* cell = cg.getGeometry(id);
        const GlobalPoint g = cell ? cell->getPosition() : GlobalPoint();
        p.xyz(cell ? &g : 0, face(cell));
      }
    }
    {  // HCAL: QIE8 codes per time sample; soi = index of the sample of the triggered crossing
      const std::string soi = "soi: index of the sample from the triggered bunch crossing (sample of interest; counted from 0)";
      edm::Handle<HBHEDigiCollection> hbhe;
      e.getByLabel("hcalDigis", hbhe);
      const int nb = maxSamples(*hbhe);
      const std::string q8 = " time samples 25 ns apart; 7-bit nonlinear QIE8 code (0-127). Converting it to charge needs the lookup table from the conditions database";
      struct { std::string operator()(int n) const {
        return "time0_ns-time" + std::to_string(n - 1) + "_ns: time of each sample relative to the triggered collision, (k - soi) x 25 ns. The collision's signal is in the soi sample and often spills into the next";
      } } tq;
      const std::string n1[] = {evt, "HCAL barrel (HB) and endcap (HE): brass and plastic scintillator read by hybrid photodiodes. One row per channel read out (zero-suppressed).",
                                "part: HB = barrel; HE = endcap", "ieta: tower index in eta (HB |ieta| 1-16; HE |ieta| 16-29)",
                                "iphi: tower index in phi (1-72)", "depth: longitudinal segment counted from the inside (HB 1-2; HE 1-3)", soi,
                                "adc0-adc" + std::to_string(nb - 1) + ": " + std::to_string(nb) + q8, tq(nb), posHead + "front face of the cell" + posTail};
      Csv b(dir, "hcal_hbhe.csv", "part,ieta,iphi,depth,soi," + cols("adc", nb) + tcols(nb) + "x_cm,y_cm,z_cm", notes(n1, n1 + 10), "Cell: " + facing);
      for (HBHEDigiCollection::const_iterator it = hbhe->begin(); it != hbhe->end(); ++it) {
        const HcalDetId id(it->id());
        b << (id.subdet() == HcalBarrel ? "HB" : "HE") << id.ieta() << id.iphi() << id.depth() << it->presamples();
        for (int k = 0; k < nb; ++k) b << (k < it->size() ? it->sample(k).adc() : 0);
        for (int k = 0; k < nb; ++k) b << (k - it->presamples()) * 25;
        const CaloCellGeometry* cell = cg.getGeometry(id);
        const GlobalPoint g = cell ? cell->getPosition() : GlobalPoint();
        b.xyz(cell ? &g : 0, face(cell));
      }
      edm::Handle<HFDigiCollection> hf;
      e.getByLabel("hcalDigis", hf);
      const int nf = maxSamples(*hf);
      const std::string n2[] = {evt, "HCAL forward (HF): steel with quartz fibres read by photomultipliers. One row per channel read out (zero-suppressed in 2012).",
                                "ieta: tower index in eta (|ieta| 29-41)", "iphi: tower index in phi (odd numbers 1-71; every 4th from 3 for |ieta| 40-41)",
                                "depth: 1 = long fibres; 2 = short fibres", soi,
                                "adc0-adc" + std::to_string(nf - 1) + ": " + std::to_string(nf) + q8, tq(nf), posHead + "front face of the cell" + posTail};
      Csv h(dir, "hcal_hf.csv", "ieta,iphi,depth,soi," + cols("adc", nf) + tcols(nf) + "x_cm,y_cm,z_cm", notes(n2, n2 + 9), "Cell: " + facing);
      for (HFDigiCollection::const_iterator it = hf->begin(); it != hf->end(); ++it) {
        const HcalDetId id(it->id());
        h << id.ieta() << id.iphi() << id.depth() << it->presamples();
        for (int k = 0; k < nf; ++k) h << (k < it->size() ? it->sample(k).adc() : 0);
        for (int k = 0; k < nf; ++k) h << (k - it->presamples()) * 25;
        const CaloCellGeometry* cell = cg.getGeometry(id);
        const GlobalPoint g = cell ? cell->getPosition() : GlobalPoint();
        h.xyz(cell ? &g : 0, face(cell));
      }
      edm::Handle<HODigiCollection> ho;
      e.getByLabel("hcalDigis", ho);
      const int nh = maxSamples(*ho);
      const std::string n3[] = {evt, "HCAL outer (HO): scintillator outside the solenoid read by hybrid photodiodes. One row per channel read out (zero-suppressed).",
                                "ieta: tower index in eta (-15 to -1 and 1 to 15)", "iphi: tower index in phi (1-72)",
                                "depth: always 4 (HO is a single layer)", soi,
                                "adc0-adc" + std::to_string(nh - 1) + ": " + std::to_string(nh) + q8, tq(nh), posHead + "front face of the cell" + posTail};
      Csv o(dir, "hcal_ho.csv", "ieta,iphi,depth,soi," + cols("adc", nh) + tcols(nh) + "x_cm,y_cm,z_cm", notes(n3, n3 + 9), "Tile: " + facing);
      for (HODigiCollection::const_iterator it = ho->begin(); it != ho->end(); ++it) {
        const HcalDetId id(it->id());
        o << id.ieta() << id.iphi() << id.depth() << it->presamples();
        for (int k = 0; k < nh; ++k) o << (k < it->size() ? it->sample(k).adc() : 0);
        for (int k = 0; k < nh; ++k) o << (k - it->presamples()) * 25;
        const CaloCellGeometry* cell = cg.getGeometry(id);
        const GlobalPoint g = cell ? cell->getPosition() : GlobalPoint();
        o.xyz(cell ? &g : 0, face(cell));
      }
    }
    {  // muon system
      edm::ESHandle<DTGeometry> dtH;
      es.get<MuonGeometryRecord>().get(dtH);
      const std::string nd[] = {evt, "Drift tubes (DT; muon barrel). One row per wire hit. Only a time is recorded; there is no amplitude.",
                                "wheel: -2 to +2 (wheel 0 is at z = 0)", "station: 1-4 = MB1-MB4 from the inside out",
                                "sector: 1-12 in phi (30 deg each); 13 and 14 are the second MB4 chambers of sectors 4 and 10",
                                "superlayer: 1 and 3 measure r-phi; 2 measures z (MB4 has no superlayer 2)", "layer: 1-4 within the superlayer",
                                "wire: wire number in the layer", "hit: index of the hit when a wire fired more than once (0 1 2 ...)",
                                "tdc_counts: raw TDC time (1 count = 25/32 ns)",
                                "time_ns: tdc_counts x 25/32. It still includes the trigger latency and per-chamber offsets so it is not yet the drift time",
                                posHead + "midpoint of the wire" + posTail};
      Csv d(dir, "dt.csv", "wheel,station,sector,superlayer,layer,wire,hit,tdc_counts,time_ns,x_cm,y_cm,z_cm", notes(nd, nd + 12),
            "Drift cell: 4.2 cm wide around the wire and as long as the wire (the hit is somewhere in the cell; its time says how far from the wire).");
      edm::Handle<DTDigiCollection> dt;
      e.getByLabel("muonDTDigis", dt);
      for (DTDigiCollection::DigiRangeIterator r = dt->begin(); r != dt->end(); ++r) {
        const DTLayerId& id = (*r).first;
        const DTLayer* l = dtH->layer(id);
        for (DTDigiCollection::const_iterator x = (*r).second.first; x != (*r).second.second; ++x) {
          d << id.wheel() << id.station() << id.sector() << id.superlayer() << id.layer() << x->wire() << x->number() << x->countsTDC() << x->time();
          GlobalPoint g;
          Box ol;
          if (l) {
            const DTTopology& tp = l->specificTopology();
            const float w = tp.wirePosition(x->wire()), hw = tp.cellWidth() / 2, hl = tp.cellLenght() / 2;
            g = l->toGlobal(LocalPoint(w, 0, 0));
            ol = quad(*l, LocalPoint(w - hw, -hl, 0), LocalPoint(w + hw, -hl, 0), LocalPoint(w + hw, hl, 0), LocalPoint(w - hw, hl, 0));
          }
          d.xyz(l ? &g : 0, ol);
        }
      }
      edm::ESHandle<CSCGeometry> cscH;
      es.get<MuonGeometryRecord>().get(cscH);
      const std::string csc = "Cathode strip chambers (CSC; muon endcaps): ";
      const std::string cscId[] = {"zside: +1/-1 = endcap at positive/negative z", "station: 1-4 = ME1-ME4",
                                   "ring: 1-3 in station 1 and 1-2 in stations 2-4 (ring 1 is innermost; in 2012 ring 2 of station 4 had only a few prototype chambers)",
                                   "chamber: chamber number in phi (1-36; 1-18 in ring 1 of stations 2-4)", "layer: 1-6"};
      std::vector<std::string> ns(1, evt);
      ns.push_back(csc + "cathode strips. Whole front-end boards are read out around a hit so many rows are pedestal only. "
                   "ME1/1 is split here: ring 1 = ME1/1b and ring 4 = ME1/1a (its high-eta end). In 2012 the 48 ME1/1a strips were "
                   "read out as 16 channels, each joining strips k, k+16 and k+32.");
      ns.insert(ns.end(), cscId, cscId + 5);
      ns.push_back("strip: strip number in the layer (1-80; ME1/1b 1-64; ME1/1a 1-16, ganged)");
      edm::Handle<CSCStripDigiCollection> cs;
      e.getByLabel(edm::InputTag("muonCSCDigis", "MuonCSCStripDigi"), cs);
      int nsa = 0;
      for (CSCStripDigiCollection::DigiRangeIterator r = cs->begin(); r != cs->end(); ++r)
        for (CSCStripDigiCollection::const_iterator x = (*r).second.first; x != (*r).second.second; ++x)
          nsa = std::max(nsa, int(x->getADCCounts().size()));
      ns.push_back("adc0-adc" + std::to_string(nsa - 1) + ": " + std::to_string(nsa) + " time samples 50 ns apart; 12-bit ADC. The pedestal is about 500-1000 and differs per strip");
      ns.push_back("time0_ns-time" + std::to_string(nsa - 1) + "_ns: time of each sample relative to the triggered collision, (k - 4) x 50 ns. Its pulse peaks at adc4");
      ns.push_back(posHead + "centre of the strip (for ganged ME1/1a channels: of the first strip k)" + posTail);
      Csv s(dir, "csc_strips.csv", "zside,station,ring,chamber,layer,strip," + cols("adc", nsa) + tcols(nsa) + "x_cm,y_cm,z_cm", ns,
            "Strip: the cathode strip over its whole length and one strip wide.");
      for (CSCStripDigiCollection::DigiRangeIterator r = cs->begin(); r != cs->end(); ++r) {
        const CSCDetId& id = (*r).first;
        const CSCLayer* l = cscH->layer(id);
        for (CSCStripDigiCollection::const_iterator x = (*r).second.first; x != (*r).second.second; ++x) {
          s << (id.endcap() == 1 ? 1 : -1) << id.station() << id.ring() << id.chamber() << id.layer() << x->getStrip();
          const std::vector<int> a = x->getADCCounts();
          for (int k = 0; k < nsa; ++k) s << (k < int(a.size()) ? a[k] : 0);
          for (int k = 0; k < nsa; ++k) s << (k - kCscStripColl) * 50;
          GlobalPoint g;
          if (l) g = l->toGlobal(l->geometry()->topology()->localPosition(MeasurementPoint(x->getStrip() - 0.5, 0)));
          s.xyz(l ? &g : 0, l ? strips(*l, *l->geometry()->topology(), x->getStrip() - 1, x->getStrip()) : Box());
        }
      }
      std::vector<std::string> nw(1, evt);
      nw.push_back(csc + "anode wire groups. One row per wire group that fired.");
      nw.insert(nw.end(), cscId, cscId + 5);
      nw.push_back("wiregroup: wire group number in the layer");
      nw.push_back("timebins_on: the 25 ns time bins (0-15) in which the wire group fired; space-separated");
      nw.push_back("times_ns: the same bins as times relative to the triggered collision, (bin - 8) x 25 ns; in-time wire groups fire from bin 8");
      nw.push_back(posHead + "centre of the wire group" + posTail);
      Csv w(dir, "csc_wires.csv", "zside,station,ring,chamber,layer,wiregroup,timebins_on,times_ns,x_cm,y_cm,z_cm", nw,
            "Wire group: the band of wires read out together, as long as its middle wire.");
      edm::Handle<CSCWireDigiCollection> cw;
      e.getByLabel(edm::InputTag("muonCSCDigis", "MuonCSCWireDigi"), cw);
      for (CSCWireDigiCollection::DigiRangeIterator r = cw->begin(); r != cw->end(); ++r) {
        const CSCDetId& id = (*r).first;
        const CSCLayer* l = cscH->layer(id);
        for (CSCWireDigiCollection::const_iterator x = (*r).second.first; x != (*r).second.second; ++x) {
          w << (id.endcap() == 1 ? 1 : -1) << id.station() << id.ring() << id.chamber() << id.layer() << x->getWireGroup() << bins(x->getTimeBinsOn()) << times(x->getTimeBinsOn(), kCscWireColl);
          GlobalPoint g;
          Box ol;
          if (l) {
            const CSCLayerGeometry* lg = l->geometry();
            const int wg = x->getWireGroup();
            g = l->centerOfWireGroup(wg);
            const LocalPoint m = lg->localCenterOfWireGroup(wg);
            const float a = lg->wireAngle(), hl = lg->lengthOfWireGroup(wg) / 2, hw = lg->numberOfWiresPerGroup(wg) * lg->wirePitch() / 2;
            const LocalVector u(std::cos(a) * hl, std::sin(a) * hl, 0), v(-std::sin(a) * hw, std::cos(a) * hw, 0);
            ol = quad(*l, m - u - v, m + u - v, m + u + v, m - u + v);
          }
          w.xyz(l ? &g : 0, ol);
        }
      }
      std::vector<std::string> nc(1, evt);
      nc.push_back(csc + "comparator hits. The strip comparators find which half-strip a muon crossed; they feed the trigger.");
      nc.insert(nc.end(), cscId, cscId + 5);
      nc.push_back("strip: strip number in the layer. ME1/1 (ring 1) counts 1-80: 1-64 are ME1/1b strips and 65-80 are the 16 ganged ME1/1a channels");
      nc.push_back("half: 0 = left half of the strip; 1 = right half");
      nc.push_back("timebins_on: the 25 ns time bins (0-15) in which the comparator fired; space-separated");
      nc.push_back("times_ns: the same bins as times relative to the triggered collision, (bin - 7) x 25 ns; in-time comparators fire from bin 7");
      nc.push_back(posHead + "centre of the strip" + posTail);
      Csv c(dir, "csc_comparators.csv", "zside,station,ring,chamber,layer,strip,half,timebins_on,times_ns,x_cm,y_cm,z_cm", nc,
            "Half-strip: the half of the strip the comparator picked, over the whole strip length.");
      edm::Handle<CSCComparatorDigiCollection> cc;
      e.getByLabel(edm::InputTag("muonCSCDigis", "MuonCSCComparatorDigi"), cc);
      for (CSCComparatorDigiCollection::DigiRangeIterator r = cc->begin(); r != cc->end(); ++r) {
        const CSCDetId& id = (*r).first;
        for (CSCComparatorDigiCollection::const_iterator x = (*r).second.first; x != (*r).second.second; ++x) {
          c << (id.endcap() == 1 ? 1 : -1) << id.station() << id.ring() << id.chamber() << id.layer() << x->getStrip() << x->getComparator() << bins(x->getTimeBinsOn()) << times(x->getTimeBinsOn(), kCscCompColl);
          // ME1/1a comparators come in ring 1 after strip 64: they are channels 1-16 of the ring-4 (ME1/1a) layer
          const bool me1a = id.station() == 1 && id.ring() == 1 && x->getStrip() > 64;
          const CSCLayer* l = cscH->layer(me1a ? CSCDetId(id.endcap(), 1, 4, id.chamber(), id.layer()) : id);
          const int strip = me1a ? x->getStrip() - 64 : x->getStrip();
          GlobalPoint g;
          if (l) g = l->toGlobal(l->geometry()->topology()->localPosition(MeasurementPoint(strip - 0.5, 0)));
          const float s0 = strip - 1 + 0.5f * x->getComparator();
          c.xyz(l ? &g : 0, l ? strips(*l, *l->geometry()->topology(), s0, s0 + 0.5f) : Box());
        }
      }
      edm::ESHandle<RPCGeometry> rpcH;
      es.get<MuonGeometryRecord>().get(rpcH);
      const std::string nr[] = {evt, "Resistive plate chambers (RPC; muon barrel and endcaps). One row per strip hit. Hit or no hit; no amplitude.",
                                "region: 0 = barrel; -1/+1 = endcap at negative/positive z",
                                "ring: the wheel in the barrel (-2 to +2); the ring in the endcap (2-3)",
                                "station: 1-4 in the barrel; 1-3 in the endcap (2012)",
                                "sector: 1-12 in the barrel (30 deg each); 1-6 in the endcap (60 deg each)",
                                "layer: 1 = inner and 2 = outer chamber in barrel stations 1-2; 1 elsewhere",
                                "subsector: chamber within the sector (1-6 in the endcap at 10 deg each)",
                                "roll: eta partition of the chamber (1-3)", "strip: strip number in the roll",
                                "bx: bunch crossing of the hit relative to the triggered one (0)",
                                "time_ns: bx x 25, the time of the hit's bunch crossing relative to the triggered collision",
                                posHead + "centre of the strip" + posTail};
      Csv p(dir, "rpc.csv", "region,ring,station,sector,layer,subsector,roll,strip,bx,time_ns,x_cm,y_cm,z_cm", notes(nr, nr + 13),
            "Strip: the strip over its whole length and one strip wide.");
      edm::Handle<RPCDigiCollection> rpc;
      e.getByLabel("muonRPCDigis", rpc);
      for (RPCDigiCollection::DigiRangeIterator r = rpc->begin(); r != rpc->end(); ++r) {
        const RPCDetId& id = (*r).first;
        const RPCRoll* roll = rpcH->roll(id);
        for (RPCDigiCollection::const_iterator x = (*r).second.first; x != (*r).second.second; ++x) {
          p << id.region() << id.ring() << id.station() << id.sector() << id.layer() << id.subsector() << id.roll() << x->strip() << x->bx() << x->bx() * 25;
          GlobalPoint g;
          if (roll) g = roll->toGlobal(roll->centreOfStrip(x->strip()));
          p.xyz(roll ? &g : 0, roll ? strips(*roll, roll->specificTopology(), x->strip() - 1, x->strip()) : Box());
        }
      }
      inventory(dir, tk, cg, *dtH, *cscH, *rpcH);
    }
    std::ofstream fed((dir + "/fed.csv").c_str());
    const std::string nf[] = {evt, "Raw data size per FED: the readout board that sends one data block per event to the DAQ.",
                              "fed_id: FED number (see DataFormats/FEDRawData/interface/FEDNumbering.h of CMSSW_5_3)",
                              "subsystem: the detector the FED belongs to; other = not listed in FEDNumbering.h",
                              "bytes: size of the FED's data block in this event including its header and trailer"};
    for (int i = 0; i < 5; ++i) fed << "# " << nf[i] << '\n';
    fed << "fed_id,subsystem,bytes\n";
    edm::Handle<FEDRawDataCollection> raw;
    e.getByLabel(raw_, raw);
    for (int id = 0; id <= FEDNumbering::lastFEDId(); ++id)
      if (const size_t n = raw->FEDData(id).size()) fed << id << ',' << fedSystem(id) << ',' << n << '\n';
  }

private:
  static std::string bins(const std::vector<int>& v) {
    std::string s;
    for (size_t i = 0; i < v.size(); ++i) s += (s.empty() ? "" : " ") + std::to_string(v[i]);
    return s;
  }
  // the same bins as times relative to the triggered collision, with k0 the bin where in-time hits land
  static std::string times(const std::vector<int>& v, int k0) {
    std::string s;
    for (size_t i = 0; i < v.size(); ++i) s += (s.empty() ? "" : " ") + std::to_string((v[i] - k0) * 25);
    return s;
  }
  // every readout element of the detector, read out or not, with its address and size in channels: the modules,
  // layers and rolls of the tracker and muon system, and the cells of the calorimeters (the ECAL barrel is a full
  // 170 x 360 grid and is not listed). Into inventory/; the same for every event
  void inventory(const std::string& dir, const TrackerGeometry& tk, const CaloGeometry& cg, const DTGeometry& dtg,
                 const CSCGeometry& cscg, const RPCGeometry& rpcg) const {
    const std::string d = dir + "/inventory/";
    boost::filesystem::create_directories(d);
    const std::string all = "Every readout element of the CMS detector (2012), whether read out in this event or not.";
    const std::string ends = "Global CMS coordinates in cm.";
    const std::string axes = "ux uy uz / vx vy vz: global direction of the module's local x axis (along which row or strip numbers grow) / local y axis (column numbers)";
    {
      const std::string n[] = {all, "Pixel modules. " + ends, "part: BPix or FPix; layer: BPix layer 1-3 or FPix disk 1-2",
                               "side: FPix 1 = negative z and 2 = positive z; 0 for BPix", "ladder: BPix ladder or FPix blade",
                               "module: BPix module (1-8 along z) or FPix panel (1-2)", "nrows ncols: pixels per module",
                               "cx cy cz: module centre", axes};
      Inv p(d + "pixel.csv", notes(n, n + 9), "detid,part,layer,side,ladder,module,nrows,ncols,cx,cy,cz,ux,uy,uz,vx,vy,vz");
      const std::string m[] = {all, "Strip sensors. " + ends, "part: TIB TID TOB TEC; layer: barrel layer or disk",
                               "side: TID/TEC 1 = negative z and 2 = positive z; 0 in the barrel", "ring: TID 1-3 or TEC 1-7; 0 in the barrel",
                               "stereo: 1 = stereo sensor of a double-sided module", "nstrips: strips in the sensor", "cx cy cz: sensor centre", axes};
      Inv q(d + "strip.csv", notes(m, m + 9), "detid,part,layer,side,ring,stereo,nstrips,cx,cy,cz,ux,uy,uz,vx,vy,vz");
      const char* part[] = {"", "", "", "TIB", "TID", "TOB", "TEC"};
      for (TrackerGeometry::DetUnitContainer::const_iterator it = tk.detUnits().begin(); it != tk.detUnits().end(); ++it) {
        const DetId id = (*it)->geographicalId();
        const BoundPlane& s = (*it)->surface();
        if (const PixelGeomDetUnit* pu = dynamic_cast<const PixelGeomDetUnit*>(*it)) {
          const bool b = id.subdetId() == 1;
          p << id.rawId() << (b ? "BPix" : "FPix") << layerOf(id) << (b ? 0u : PXFDetId(id).side())
            << (b ? PXBDetId(id).ladder() : PXFDetId(id).blade()) << (b ? PXBDetId(id).module() : PXFDetId(id).panel())
            << pu->specificTopology().nrows() << pu->specificTopology().ncolumns();
          p.p(s.position()).v(s.toGlobal(LocalVector(1, 0, 0))).v(s.toGlobal(LocalVector(0, 1, 0))).end();
        } else if (const StripGeomDetUnit* su = dynamic_cast<const StripGeomDetUnit*>(*it)) {
          const int sd = id.subdetId();
          q << id.rawId() << part[sd] << layerOf(id) << (sd == 4 ? TIDDetId(id).side() : sd == 6 ? TECDetId(id).side() : 0u)
            << (sd == 4 ? TIDDetId(id).ring() : sd == 6 ? TECDetId(id).ring() : 0u) << int(SiStripDetId(id).stereo() != 0)
            << su->specificTopology().nstrips();
          q.p(s.position()).v(s.toGlobal(LocalVector(1, 0, 0))).v(s.toGlobal(LocalVector(0, 1, 0))).end();
        }
      }
    }
    {
      const std::string ne[] = {all, "ECAL endcap crystals: zside -1/+1, ix iy 1-100"};
      Inv e(d + "ecal_endcap.csv", notes(ne, ne + 2), "zside,ix,iy");
      const std::vector<DetId>& eeIds = cg.getValidDetIds(DetId::Ecal, EcalEndcap);
      for (size_t i = 0; i < eeIds.size(); ++i) {
        const EEDetId id(eeIds[i]);
        e << id.zside() << id.ix();
        e.o << id.iy() << '\n';
      }
      const std::string ns[] = {all, "ECAL preshower sensors (32 strips each). " + ends, "x1 y1 / x32 y32: centre of strip 1 / strip 32"};
      Inv s(d + "ecal_preshower.csv", notes(ns, ns + 3), "zside,plane,six,siy,x1,y1,x32,y32");
      std::map<std::array<int, 4>, std::array<float, 4> > sensors;
      const std::vector<DetId>& esIds = cg.getValidDetIds(DetId::Ecal, EcalPreshower);
      for (size_t i = 0; i < esIds.size(); ++i) {
        const ESDetId id(esIds[i]);
        if (id.strip() != 1 && id.strip() != 32) continue;
        const GlobalPoint g = cg.getGeometry(id)->getPosition();
        const std::array<int, 4> k = {{id.zside(), id.plane(), id.six(), id.siy()}};
        std::array<float, 4>& v = sensors[k];
        v[id.strip() == 1 ? 0 : 2] = g.x();
        v[id.strip() == 1 ? 1 : 3] = g.y();
      }
      for (std::map<std::array<int, 4>, std::array<float, 4> >::const_iterator it = sensors.begin(); it != sensors.end(); ++it) {
        s << it->first[0] << it->first[1] << it->first[2] << it->first[3] << it->second[0] << it->second[1] << it->second[2];
        s.o << it->second[3] << '\n';
      }
      const std::string nh[] = {all, "HCAL cells: part HB HE HO HF"};
      Inv h(d + "hcal.csv", notes(nh, nh + 2), "part,ieta,iphi,depth");
      const HcalSubdetector subs[] = {HcalBarrel, HcalEndcap, HcalOuter, HcalForward};
      const char* names[] = {"HB", "HE", "HO", "HF"};
      for (int k = 0; k < 4; ++k) {
        const std::vector<DetId>& ids = cg.getValidDetIds(DetId::Hcal, subs[k]);
        for (size_t i = 0; i < ids.size(); ++i) {
          const HcalDetId id(ids[i]);
          h << names[k] << id.ieta() << id.iphi();
          h.o << id.depth() << '\n';
        }
      }
    }
    {
      const std::string nt[] = {all, "DT layers. " + ends, "first nwires: first wire number and number of wires",
                                "x0 y0 z0 / x1 y1 z1: midpoint of the first / last wire"};
      Inv t(d + "dt.csv", notes(nt, nt + 4), "wheel,station,sector,superlayer,layer,first,nwires,x0,y0,z0,x1,y1,z1");
      for (std::vector<DTLayer*>::const_iterator it = dtg.layers().begin(); it != dtg.layers().end(); ++it) {
        const DTLayer* l = *it;
        const DTLayerId id = l->id();
        const DTTopology& tp = l->specificTopology();
        t << id.wheel() << id.station() << id.sector() << id.superlayer() << id.layer() << tp.firstChannel() << tp.channels();
        t.p(l->toGlobal(LocalPoint(tp.wirePosition(tp.firstChannel()), 0, 0)))
            .p(l->toGlobal(LocalPoint(tp.wirePosition(tp.lastChannel()), 0, 0))).end();
      }
      const std::string nc[] = {all, "CSC layers (ME1/1: ring 1 = ME1/1b; ring 4 = ME1/1a). " + ends, "nstrips nwiregroups: per layer",
                                "s1 / sN: centre of strip 1 / the last strip; w1 / wN: centre of wire group 1 / the last one"};
      Inv c(d + "csc.csv", notes(nc, nc + 4), "zside,station,ring,chamber,layer,nstrips,nwiregroups,s1x,s1y,s1z,sNx,sNy,sNz,w1x,w1y,w1z,wNx,wNy,wNz");
      for (std::vector<CSCLayer*>::const_iterator it = cscg.layers().begin(); it != cscg.layers().end(); ++it) {
        const CSCLayer* l = *it;
        const CSCDetId id = l->id();
        const CSCLayerGeometry* lg = l->geometry();
        const int ns = lg->numberOfStrips(), nw = lg->numberOfWireGroups();
        c << (id.endcap() == 1 ? 1 : -1) << id.station() << id.ring() << id.chamber() << id.layer() << ns << nw;
        c.p(l->toGlobal(lg->topology()->localPosition(MeasurementPoint(0.5, 0))))
            .p(l->toGlobal(lg->topology()->localPosition(MeasurementPoint(ns - 0.5, 0))));
        if (nw > 0) c.p(l->toGlobal(lg->localCenterOfWireGroup(1))).p(l->toGlobal(lg->localCenterOfWireGroup(nw)));
        else c << "" << "" << "" << "" << "" << "";
        c.end();
      }
      const std::string nr[] = {all, "RPC rolls. " + ends, "x1 y1 z1 / xN yN zN: centre of strip 1 / the last strip"};
      Inv r(d + "rpc.csv", notes(nr, nr + 3), "region,ring,station,sector,layer,subsector,roll,nstrips,x1,y1,z1,xN,yN,zN");
      for (std::vector<RPCRoll*>::const_iterator it = rpcg.rolls().begin(); it != rpcg.rolls().end(); ++it) {
        const RPCRoll* roll = *it;
        const RPCDetId id = roll->id();
        r << id.region() << id.ring() << id.station() << id.sector() << id.layer() << id.subsector() << id.roll() << roll->nstrips();
        r.p(roll->toGlobal(roll->centreOfStrip(1))).p(roll->toGlobal(roll->centreOfStrip(roll->nstrips()))).end();
      }
    }
  }

  const std::string dir_;
  const edm::InputTag raw_;
};

DEFINE_FWK_MODULE(EventCsvDumper);

// ResidualHelmholtzGeneralizedExponential::all() against independent references.
//
// all() evaluates the Power, Exponential, Lemmon2005 and double-exponential terms through a kernel
// precomputed in finish() (the delta factors B_k as polynomials in y = c*delta^l, the tau factors as
// polynomials in z = omega*tau^m) and the Gaussian terms term by term (factors by the product rule,
// scaled_factors in src/Helmholtz.cpp).  Two references, neither of which shares that algebra:
//
//   * 50-digit mpmath values (dev/scripts/gen_genexp_reference.py; the same table to all 17 printed
//     digits at 80 digits) at delta = 1e-6, 1e-4, 1e-3 and 0.05, for seven fluids and three
//     departure functions, with a tight tolerance: 1e-12 relative plus 1e-14 of the same derivative
//     with every n_i replaced by |n_i|.  This is the accuracy check.  At small delta the delta
//     factors of terms with d < 4 nearly cancel; the former per-term chain lost up to all digits of
//     the 4th delta-derivative at delta = 1e-6 (Hydrogen: -38.8 against the true -3.38), for Power
//     and Gaussian terms alike, and master fails these anchors.  Hydrogen and DimethylEther are here
//     because their Gaussians matter at low density; Water's (eta = 20) do not.
//   * Multicomplex differentiation of one_mcx(), on a (tau, delta) grid down to delta = 1e-3.  It
//     catches structural errors: a wrong coefficient, a mis-classified or dropped term.  It is not
//     an accuracy check, and its delta <= 0.05 rows resolve only ~1e-5 relative, because
//     multicomplex inherits the cancellation of the expression it differentiates.  one_mcx forms
//     integer powers by multiplication (with exp(d ln delta) the 4th derivative at delta = 1e-3 was
//     off ~1e-7 relative), but its product rule still cancels where a B factor vanishes: Water's
//     d = l = 6, t = 50 term is ~3e18 at tau = 2.5, and at delta = 1 its B_1 = 6 - 6*delta^6 = 0
//     comes out as 6/e - 6/e, a few ulps of 2e19.  So its tolerance is scaled by piece_scale(), an
//     estimate of the size of the pieces any evaluation of that field forms.

#include "CoolProp/AbstractState.h"
#include "Backends/Helmholtz/HelmholtzEOSMixtureBackend.h"
#include "CoolProp/CoolPropFluid.h"
#include "CoolProp/CoolProp.h"
#include "CoolProp/fluids/Helmholtz.h"
#include "Backends/Helmholtz/ExcessHEFunction.h"
#include "Backends/Helmholtz/MixtureParameters.h"

#if defined(ENABLE_CATCH)
#    include <catch2/catch_all.hpp>

#    include <array>
#    include <chrono>
#    include <cmath>
#    include <cstdio>
#    include <functional>
#    include <memory>
#    include <string>
#    include <vector>

using namespace CoolProp;

namespace {

ResidualHelmholtzGeneralizedExponential genexp_of(const std::string& fluid) {
    std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
    auto* heos = dynamic_cast<HelmholtzEOSMixtureBackend*>(AS.get());
    REQUIRE(heos != nullptr);
    return heos->get_components().at(0).EOS().alphar.GenExp;  // a copy, finished
}

ResidualHelmholtzGeneralizedExponential genexp_of_departure(const std::string& name) {
    std::unique_ptr<DepartureFunction> dep(get_departure_function(name));
    REQUIRE(dep != nullptr);
    return dep->phi;  // a copy, finished
}

struct Field
{
    const char* name;
    int ntau, ndelta;
    CoolPropDbl HelmholtzDerivatives::*member;
};
const std::array<Field, 15> fields = {{
  {"alphar", 0, 0, &HelmholtzDerivatives::alphar},
  {"dalphar_ddelta", 0, 1, &HelmholtzDerivatives::dalphar_ddelta},
  {"dalphar_dtau", 1, 0, &HelmholtzDerivatives::dalphar_dtau},
  {"d2alphar_ddelta2", 0, 2, &HelmholtzDerivatives::d2alphar_ddelta2},
  {"d2alphar_ddelta_dtau", 1, 1, &HelmholtzDerivatives::d2alphar_ddelta_dtau},
  {"d2alphar_dtau2", 2, 0, &HelmholtzDerivatives::d2alphar_dtau2},
  {"d3alphar_ddelta3", 0, 3, &HelmholtzDerivatives::d3alphar_ddelta3},
  {"d3alphar_ddelta2_dtau", 1, 2, &HelmholtzDerivatives::d3alphar_ddelta2_dtau},
  {"d3alphar_ddelta_dtau2", 2, 1, &HelmholtzDerivatives::d3alphar_ddelta_dtau2},
  {"d3alphar_dtau3", 3, 0, &HelmholtzDerivatives::d3alphar_dtau3},
  {"d4alphar_ddelta4", 0, 4, &HelmholtzDerivatives::d4alphar_ddelta4},
  {"d4alphar_ddelta3_dtau", 1, 3, &HelmholtzDerivatives::d4alphar_ddelta3_dtau},
  {"d4alphar_ddelta2_dtau2", 2, 2, &HelmholtzDerivatives::d4alphar_ddelta2_dtau2},
  {"d4alphar_ddelta_dtau3", 3, 1, &HelmholtzDerivatives::d4alphar_ddelta_dtau3},
  {"d4alphar_dtau4", 4, 0, &HelmholtzDerivatives::d4alphar_dtau4},
}};

ResidualHelmholtzGeneralizedExponential with_abs_n(ResidualHelmholtzGeneralizedExponential phi) {
    for (auto& el : phi.elements) {
        el.n = std::abs(el.n);
    }
    phi.finish();
    return phi;
}

/// Size of the largest pieces any evaluation of the (ntau, ndelta) field forms, in that field's units:
/// sum over terms of |term| * (Pd/delta)^ndelta * (Pt/tau)^ntau, where Pd and Pt bound the
/// delta- and tau-factors' parts (|d| + |l*y|*max(1, l) + the Gaussian parts, and likewise in tau).
/// Rounding in a correct evaluation is a few eps of this; a structural error is far larger.
double piece_scale(const ResidualHelmholtzGeneralizedExponential& phi, double tau, double delta, int ntau, int ndelta) {
    double S = 0;
    for (const auto& el : phi.elements) {
        double u = 0, Pd = 1 + std::abs(el.d), Pt = 1 + std::abs(el.t);
        if (el.l_double > 0) {
            const double y = el.c * std::pow(delta, el.l_double);
            u -= y;
            Pd += std::abs(el.l_double * y) * std::max(1.0, std::abs(el.l_double));
        }
        if (el.m_double != 0) {
            const double z = el.omega * std::pow(tau, el.m_double);
            u -= z;
            Pt += std::abs(el.m_double * z) * std::max(1.0, std::abs(el.m_double));
        }
        u -= el.eta1 * (delta - el.epsilon1) + el.eta2 * (delta - el.epsilon2) * (delta - el.epsilon2) + el.beta1 * (tau - el.gamma1)
             + el.beta2 * (tau - el.gamma2) * (tau - el.gamma2);
        Pd += std::abs(el.eta1) * delta + 2 * std::abs(el.eta2) * delta * (std::abs(delta - el.epsilon2) + delta);
        Pt += std::abs(el.beta1) * tau + 2 * std::abs(el.beta2) * tau * (std::abs(tau - el.gamma2) + tau);
        const double term = std::abs(el.n) * std::pow(delta, el.d) * std::pow(tau, el.t) * std::exp(u);
        S += term * std::pow(Pd / delta, ndelta) * std::pow(Pt / tau, ntau);
    }
    return S;
}

bool close(double got, double ref, double magnitude) {
    return std::abs(got - ref) <= 1e-12 * std::abs(ref) + 1e-14 * std::abs(magnitude);  // a NaN fails
}

// One fluid per term kind the kernel has to classify, with how many terms must stay generic.
struct GenExpFluid
{
    std::string name;
    std::size_t generic_terms;
};
const std::vector<GenExpFluid> genexp_fluids = {
  {"R134a", 0},          // Power only (l = 0..3)
  {"Water", 3},          // Power + 3 Gaussians (the generic path)
  {"R125", 0},           // Lemmon2005 only (tau^m in u for some terms)
  {"Methanol", 0},       // Exponential (g != 1) + double-exponential (tau in u)
  {"Fluorine", 0},       // Power + Exponential
  {"Hydrogen", 5},       // Power + 5 Gaussians that matter at low density
  {"DimethylEther", 4},  // Power + 4 Gaussians that matter at low density
};

struct Anchor
{
    const char* name;
    bool departure;  // a departure function (get_departure_function) rather than a pure fluid
    double tau, delta;
    std::array<double, 15> value;  // in the order of `fields`
};
// Generated by dev/scripts/gen_genexp_reference.py
const std::vector<Anchor> anchors = {
  {"R134a",
   false,
   1.3,
   0.001,
   {-2.699150417309164e-3, -2.6985574810104316, -5.5763315129058382e-3, 1.1770534201005725, -5.5755819362075455, -8.3757084789998629e-3,
    -2.6456613585845515e+1, 1.3437771183067891, -8.3797339789915571, -1.3725231751876998e-2, 3.6799507437254749, -4.6612562037237489e+2,
    -1.0595313379680592e+1, -1.3785868047042217e+1, -4.1750008064197533e-2}},
  {"R134a",
   false,
   0.8,
   0.05,
   {-3.6289525480081486e-2, -7.1595455742698788e-1, -1.3127459713038276e-1, 3.9144643265384715e-1, -2.6002582877902666, -1.8678438768539016e-1,
    -1.0683151269994823e-1, 1.0140822610023343, -3.6587516141994981, -3.404480289078572e-1, 9.3258231169706436e-1, 3.043999310998532e-1,
    3.1937600588554113, -6.7551410636127207, -4.5944660225003783e-1}},
  {"R134a",
   false,
   1.0,
   1e-06,
   {-1.351660708028516e-6, -1.3516603800570343, -3.559858473782551e-6, 6.5594295932389714e-1, -3.5598576875650237, -5.3287836990583384e-6,
    -1.2675087668669259e-2, 1.5724352123669495, -5.3287823581210333, -8.2648150799283842e-6, 2.030319973280746, 4.7236856919129094e-1,
    2.681865898357042, -8.2648172399860742, -6.7996936765376535e-6}},
  {"R134a",
   false,
   1.0,
   0.0001,
   {-1.3516282388724439e-4, -1.3515954417658472, -3.5597806374755896e-4, 6.5594171443612792e-1, -3.5597020141636338, -5.3286509889593315e-4,
    -1.2474197293091229e-2, 1.572481992715192, -5.3285169814797536, -8.2650301929599691e-4, 2.0280715690164473, 4.7268883412432356e-1,
    2.6792783695320271, -8.2652487589700165, -6.8022669416741311e-4}},
  {"Water",
   false,
   1.3,
   0.001,
   {-3.0755166430019579e-3, -3.078905302058129, -7.1118795932795864e-3, -6.7519345031515137, -7.1406546728826444, -1.3850336714583322e-2,
    7.5975343238326016e+1, -5.7341670421782934e+1, -1.4059248835428411e+1, -3.3436417597220812e-2, -7.0463454312848717e+2, 6.2280782280796513e+2,
    -4.1612344755225018e+2, -3.4760494924787968e+1, -1.0561235637850019e-1}},
  {"Water",
   false,
   0.8,
   0.05,
   {-3.7746454042680241e-2, -7.5135524502064932e-1, -1.4226052564961534e-1, 1.6657255156540646e-1, -2.8363971334381932, -2.6557071518939264e-1,
    1.3460509736864564, 4.8735717413144454e-1, -5.3887676839161659, -4.9178871498646133e-1, -5.5953645564859132, 7.6650465914753088,
    -1.9364706463152747, -1.1332906113532912e+1, -1.7746396337780647}},
  {"Water",
   false,
   1.0,
   1e-06,
   {-1.444253237497349e-6, -1.4442533295914594, -4.0823769972926246e-6, -1.8418601553312822e-1, -4.0823790783537674, -7.2889203645956787e-6,
    6.6154746827255924, -4.1621049752588203, -7.2889439230056931, -1.3331120132422649e-5, -2.3691155984524009e+1, 5.1930034726033766e+1,
    -4.7116673233618738e+1, -1.3331322122695675e+1, -3.5920448512267192e-5}},
  {"Water",
   false,
   1.0,
   0.0001,
   {-1.4442623440088437e-4, -1.4442715315916947, -4.0825829375255546e-4, -1.83531199637237e-1, -4.0827908722935684, -7.2912519278922929e-4,
    6.6131292828813027, -4.156964822596707, -7.2936063158462693, -1.3351111183057172e-3, -2.3690658502519817e+1, 5.191143313659286e+1,
    -4.707308405525018e+1, -1.3371298117484109e+1, -3.6063645986337262e-3}},
  {"R125",
   false,
   1.3,
   0.001,
   {-2.4644092778302472e-3, -2.4641939560968896, -4.8595347902706346e-3, 4.3302080767677969e-1, -4.8596776267157699, -6.736219007229674e-3,
    7.1209793788657185, -2.6781940226361358e-1, -6.7369054906373022, -7.6349505564398169e-3, -4.4133419751475159e+1, 5.3516733273064404e+1,
    -1.3172009899925924, -7.6397431096061328, -2.3451919109207236e-4}},
  {"R125",
   false,
   0.8,
   0.05,
   {-3.5446540719686066e-2, -6.9832255574730304e-1, -1.2093305206424061e-1, 4.1999798179811388e-1, -2.4083338373410697, -1.5449641239575028e-1,
    -2.7644711596737432e-1, 4.5162194526251788e-1, -3.0993189455768051, -3.3036248635674955e-1, -1.0432866154766688, 2.1034114617395835,
    9.2268826231586263e-2, -6.578197935784732, -2.719043939247098e-1}},
  {"R125",
   false,
   1.0,
   1e-06,
   {-1.2757149940376529e-6, -1.2757147600751161, -3.1798194243092921e-6, 4.6792545394572389e-1, -3.179819405216984, -4.4752608387554212e-6,
    1.1404841408096606, 3.8187817043308207e-2, -4.4752615029235216, -7.345590548302524e-6, -1.0588779722901978e+1, 9.60173491051604,
    -1.3283335600327863, -7.3455895554718606, -2.1000244783366182e-6}},
  {"R125",
   false,
   1.0,
   0.0001,
   {-1.2756918298839436e-4, -1.275668429867945, -3.179817518488808e-4, 4.680383099984408e-1, -3.1798155775797525, -4.4753265784685787e-4,
    1.1394362483194505, 3.9138087063699177e-2, -4.4753929691706107, -7.3454932400780733e-4, -1.0580766273476108e+1, 9.5956397117073183,
    -1.3275506486285092, -7.345395940902575, -2.0997719263705464e-4}},
  {"Methanol",
   false,
   1.3,
   0.001,
   {-3.7981986214504703e-3, -3.8034669655848189, -1.212105568022901e-2, -1.1486326965835912e+1, -1.2164029751564866e+1, -3.5389722014241388e-2,
    -2.8484573319541164e+3, -1.0832875878901736e+2, -3.5993026645315594e+1, -1.1685652259856225e-1, 2.2249967397758544e+3, -6.7132593183220417e+4,
    -1.7252154828689928e+3, -1.2912428773133618e+2, -7.6707616655344657e-1}},
  {"Methanol",
   false,
   0.8,
   0.05,
   {-4.3284712252696582e-2, -8.5836325946792677e-1, -5.3532256657409592e-2, 3.9451242108849894e-1, -1.2256194699719464, -8.4889680492902799e-1,
    6.0421126626034165, -5.7778793479087889, -1.7015856457389721e+1, -8.365248195401959e-1, -1.3284494122345637e+1, 2.6522140365811358e+1,
    2.3259145066866605, -1.8421873786061438e+1, 9.7806513402181056e-1}},
  {"Methanol",
   false,
   1.0,
   1e-06,
   {-1.4068757819200295e-6, -1.406876605711159, -4.5495562977416652e-6, -1.647578055445796, -4.5495621313496741, -1.9692208223492357e-5,
    1.2610328691789359e+1, -1.1667207694295005e+1, -1.969223013056876e+1, -1.8071473680590961e-5, 1.0705382607015147e+2, 2.4969414803991588e+1,
    -4.3814492456133586e+1, -1.8071604673482972e+1, -9.0715325791055945e-5}},
  {"Methanol",
   false,
   1.0,
   0.0001,
   {-1.4069573166385885e-4, -1.4070396541244229, -4.5501337841317488e-4, -1.6463291084050729, -4.5507170624871863, -1.9694378688497631e-3,
    1.2620923473522339e+1, -1.1664733854020481e+1, -1.9696572758616238e+1, -1.8084496794641587e-3, 1.0698215163372862e+2, 2.5007211646902819e+1,
    -4.3915365885765499e+1, -1.8097706826607779e+1, -9.0763624351596458e-3}},
  {"Fluorine",
   false,
   1.3,
   0.001,
   {-2.0511361906927584e-3, -2.0505397160400589, -3.4287164366691976e-3, 1.1910444981357907, -3.4255772303261574, -3.2887761944250734e-3,
    -5.7146528248262792, 6.2552198586451235, -3.2805618370526193, -1.4184038580344335e-3, -8.5374645557075303e-1, -6.9521435965204866e+1,
    1.6321554288315978e+1, -1.42174142119966, 1.9864887891292387e-3}},
  {"Fluorine",
   false,
   0.8,
   0.05,
   {-3.5644293852795648e-2, -7.1259328449718443e-1, -1.0092086687200937e-1, 7.9273019708929417e-2, -2.0144140065529465, -1.0319695205262001e-1,
    3.6093162882101482, 1.6725656252328421e-1, -1.9744875912074023, -1.3983269446969773e-1, -3.3583236844706639e+1, 5.2789211868693919e-1,
    3.2848454270721917, -2.0039661880716417, 4.5458000619456326e-1}},
  {"Fluorine",
   false,
   1.0,
   1e-06,
   {-1.1633525678022361e-6, -1.1633525578436887, -2.5178294626671322e-6, 1.9918663180804654e-2, -2.5178285757410918, -2.7501640982235771e-6,
    4.7051014925910447, 1.7738484284357537, -2.7501582217007136, -2.3561505407854829e-6, -3.8623021155282228e+1, -1.0957888103474332e+1,
    1.1753013610057814e+1, -2.356134106003223, 4.6542130176453486e-6}},
  {"Fluorine",
   false,
   1.0,
   0.0001,
   {-1.1633515742218053e-4, -1.163350562844929, -2.5177416748867371e-4, 2.0384278993906193e-2, -2.5176530184373514, -2.7495824798372214e-4,
    4.7012789483221128, 1.7727638537584616, -2.7489951454712869, -2.3545243157437256e-4, -3.8600096560947551e+1, -1.0952711234954562e+1,
    1.1743476401042729e+1, -2.352882490805607, 4.6506438506198067e-4}},
  {"Hydrogen",
   false,
   1.3,
   0.001,
   {-1.603827265024853e-3, -1.6036347052665441, -1.8265442940112477e-3, 3.8495758468076663e-1, -1.8266491285443508, -2.2308167526687766e-4,
    -4.8680160381694594e-1, -2.1175109546677984e-1, -2.2564686175501843e-1, 3.3598341974265553e-4, -4.0119362345726783, -6.2443500485659518,
    -5.1389002627220198, 3.2494358510926253e-1, -2.1008355961730492e-3}},
  {"Hydrogen",
   false,
   0.8,
   0.05,
   {-3.6217320363843901e-2, -7.1903032182910715e-1, -8.1653352661150685e-2, 2.2141357707335341e-1, -1.6207676101595626, -2.547127297942226e-2,
    4.8650623712594353e-1, 4.8871638716021297e-1, -4.9416359011715069e-1, 2.7226146462562354e-2, -3.0449944469242736, -2.3699194785024193e-1,
    5.4346861459524517e-1, 4.4124030339981788e-1, -4.0886606740303526e-3}},
  {"Hydrogen",
   false,
   1.0,
   1e-06,
   {-1.0681551559008998e-6, -1.0681550055148372, -1.7373279954467895e-6, 3.0077230297185835e-1, -1.7373277253747959, -3.908108541697786e-7,
    5.3298960787705629e-1, 5.4014354119736458e-1, -3.9081110375695099e-1, 6.9108233813824711e-7, -4.4532887981692342, -1.3379609886056611,
    -4.991774181271004e-1, 6.9107768459920226e-1, -1.8567962677439307e-7}},
  {"Hydrogen",
   false,
   1.0,
   0.0001,
   {-1.0681402668102369e-4, -1.0681252264456475, -1.7373012605050826e-4, 3.0082504712334852e-1, -1.7372742577212964, -3.9083557836038079e-5,
    5.3254884295433531e-1, 5.4001107090498352e-1, -3.9086056750230375e-1, 6.9062158089966073e-5, -4.4510531242191313, -1.3382064392744306,
    -5.0009013904224603e-1, 6.9015611210290767e-1, -1.8741709724610695e-5}},
  {"DimethylEther",
   false,
   1.3,
   0.001,
   {-2.4152160024507262e-3, -2.4149718383317746, -4.6180116280937873e-3, 4.8818381283239986e-1, -4.6193720430740794, -8.0214188437370524e-3,
    -4.263700744919782e-1, -2.7168855363765431, -8.0277756144667776, -1.4290301601949019e-2, 2.759795733411346e+1, 1.1847687758744366e+1,
    -1.2699091183874036e+1, -1.430318310423821e+1, 9.8167209579319389e-3}},
  {"DimethylEther",
   false,
   0.8,
   0.05,
   {-4.0119200451099649e-2, -7.8465633536527488e-1, -1.1221094406096954e-1, 6.7586546389611884e-1, -2.2287181426640555, -1.12408794501513e-1,
    -1.8684078511529787, 6.0828081301262749e-1, -2.2937087696574817, -2.9537224261346042e-1, 9.7427175132995447, -5.1750467989964529e-1,
    -1.6119746813889479, -6.1316794915760629, -1.4857715136995206}},
  {"DimethylEther",
   false,
   1.0,
   1e-06,
   {-1.3264518554685266e-6, -1.326451429870735, -2.8515141347233623e-6, 8.5119479475705498e-1, -2.8515141676348775, -3.9070584236261676e-6,
    -2.365676891108372, -6.5822359163998435e-2, -3.9070610736949243, -1.1320040276656888e-5, 1.583847807461174e+1, 2.0128069254177291,
    -5.3001300858488223, -1.1320050443442393e+1, -2.5160244381276506e-5}},
  {"DimethylEther",
   false,
   1.0,
   0.0001,
   {-1.3264097251508519e-4, -1.3263671731764925, -2.8515173896743862e-4, 8.5096067035187234e-1, -2.8515206741804475, -3.9073207440339337e-4,
    -2.3641091673758114, -6.5622963194758245e-2, -3.9075856773736252, -1.1321046687626716e-3, 1.5832708457967914e+1, 2.0153942456313034,
    -5.2979239346719259, -1.1322063162541763e+1, -2.5162562330207369e-3}},
  {"Argon-CarbonDioxide",
   true,
   1.3,
   0.001,
   {-1.4800925085311797e-3, -1.4799565183976783, -3.6261078380862191e-3, 2.7355441647491554e-1, -3.6253915037991328, -6.2298959381477065e-3,
    4.71688608963455, 1.4351226945158126, -6.2278068713284714, -4.6807325102866883e-3, -2.2223863367524561e+1, 7.3585587123811431, 4.1811189219357901,
    -4.6783772119948681, 1.8194838875553671e-3}},
  {"Argon-CarbonDioxide",
   true,
   0.8,
   0.05,
   {-1.713861918566558e-2, -3.4193279583093977e-1, -5.6991594641375418e-2, 5.9476691733464295e-2, -1.1378258220366342, -1.7836912113900693e-1,
    1.4028934087518394, 1.3209914031673979e-1, -3.5229841055553206, -2.9000921479691381e-1, -1.1293481512654184e+1, 2.9823201073596967,
    1.8779179253719724, -5.6500157681007063, 1.7337626554832724e-1}},
  {"Argon-CarbonDioxide",
   true,
   1.0,
   1e-06,
   {-6.5088750154244261e-7, -6.5088749830903731e-1, -1.9769117869139675e-6, 6.467780156254938e-3, -1.9769115888936078, -4.7347821547607447e-6,
    2.9085002075962612, 3.9604235559391328e-1, -4.7347808162675012, -5.3382295563942297e-6, -1.8093462905657739e+1, 4.9076114247313158,
    2.6769889600107847, -5.3382269122858552, 2.6263303881404587e-6}},
  {"Argon-CarbonDioxide",
   true,
   1.0,
   0.0001,
   {-6.508871766850042e-5, -6.5088684374862215e-1, -1.9768921748822942e-4, 6.7556330274387418e-3, -1.9768723566528199, -4.734649631812703e-4,
    2.9067094894955566, 3.9652814350054305e-1, -4.7345157580098559, -5.3379677801502627e-4, -1.8082661263552033e+1, 4.9062857916293302,
    2.6777233099992384, -5.3377033500916474, 2.6262199614999182e-4}},
  {"Methane-Ethane",
   true,
   1.3,
   0.001,
   {-1.2325785994428404e-4, -1.2598087266649848e-1, -2.9878818922354447e-4, -5.4319592479807421, -3.1013892083026068e-1, -5.0176403019452204e-4,
    4.2134839993261958e+1, -2.2651516257254233e+1, -5.3917223793710969e-1, -4.7864996951041063e-4, -2.5468069534694601e+2, 1.496630187759569e+2,
    -7.4668205984451115e+1, -5.6425753340895192e-1, -1.1500390305054163e-4}},
  {"Methane-Ethane",
   true,
   0.8,
   0.05,
   {-1.7398763942163034e-3, -4.1191108008242178e-2, -7.865000452346674e-3, -1.9667381759570127e-1, -2.0185076776302457e-1, -2.9864595995974808e-2,
    3.1653909991681584, -1.4536428375333358, -8.7957849120237865e-1, -9.687819329847322e-2, -2.8094119301077406e+1, 1.7792601580696162e+1,
    -9.7143570357815918, -3.386106649396606, -2.2755015910941424e-1}},
  {"Methane-Ethane",
   true,
   1.0,
   1e-06,
   {-5.3440209100614448e-8, -5.3440861131484541e-2, -1.6566619455720359e-7, -1.3040574080519871, -1.6566976219529486e-1, -3.4790775268120448e-7,
    1.2996362694714674e+1, -7.1352569433308538, -3.4792398881886677e-1, -3.8273554111499741e-7, -9.7303659531540361e+1, 5.7717522412835666e+1,
    -3.2472208109606808e+1, -3.8279041397911546e-1, -3.8379308716633467e-8}},
  {"Methane-Ethane",
   true,
   1.0,
   0.0001,
   {-5.3504738931088589e-6, -5.356989914193925e-2, -1.6601929646153638e-5, -1.3027712448743273, -1.6637586984805151e-1, -3.4951480096020188e-5,
    1.2986732888820717e+1, -7.1295447292871554, -3.5113774941142471e-1, -3.8816707309063439e-5, -9.7237880249786579e+1, 5.7680745005156208e+1,
    -3.2452249811941369e+1, -3.9365257858837957e-1, -4.9389725717975965e-6}},
  {"CarbonDioxide-Hydrogen-Beckmueller2021",
   true,
   1.3,
   0.001,
   {-3.5433790486303018e-3, -3.5394590078675095, -8.7854006348945619e-3, 7.8378238387672414, -8.7759400012382833, -8.0152798770971738e-3,
    -6.7781577057244197, 1.8917675523070421e+1, -8.0068158328772664, 3.4168181852485176e-2, -2.0373257153796828e+1, -1.0790338545273497e+1,
    1.6928778776803641e+1, 3.4136920922155837e+1, 1.6351165181362726e-1}},
  {"CarbonDioxide-Hydrogen-Beckmueller2021",
   true,
   0.8,
   0.05,
   {-2.3071844836716899e-2, -4.3080218996995488e-1, -1.5830447080912043e-1, 1.1916581679725005, -3.0046576711111717, -4.631086614101122e-1,
    -2.0304026682847929, 6.3339307855813468, -8.6698365605934769, -6.0273257206026999e-1, -2.7593650414717934e-1, -7.5494317622451706,
    2.3401582611539322e+1, -1.1352535665504565e+1, 3.180899880996411e-1}},
  {"CarbonDioxide-Hydrogen-Beckmueller2021",
   true,
   1.0,
   1e-06,
   {-1.3718428432930385e-6, -1.3718412712672363, -5.5254363070234792e-6, 3.1440503929221498, -5.5254303514791138, -1.1814409940812742e-5,
    -3.6350200235738419, 1.1911085577711751e+1, -1.1814396505618896e+1, -4.4693156145760918e-6, -6.3239500073170828, -9.4605097326933545,
    2.6870384292571332e+1, -4.4693174096157929, 7.7889180165062226e-5}},
  {"CarbonDioxide-Hydrogen-Beckmueller2021",
   true,
   1.0,
   0.0001,
   {-1.3716872186766695e-4, -1.3715300280927751, -5.5248467235863486e-4, 3.1436904949566135, -5.5242512003734874, -1.1813079873291184e-3,
    -3.6356458729730242, 1.1910148825462306e+1, -1.1811736387585735e+1, -4.4694932685711662e-4, -6.3194722713811739, -9.4637779701884072,
    2.6869373795379035e+1, -4.4696726615617986, 7.7879967873064673e-3}},
};

}  // namespace

TEST_CASE("Generalized-exponential alphar derivatives match multicomplex differentiation", "[helmholtz][genexp]") {
    for (const auto& gf : genexp_fluids) {
        const std::string& fluid = gf.name;
        ResidualHelmholtzGeneralizedExponential phi = genexp_of(fluid);
        CAPTURE(fluid, phi.generic_terms.size(), phi.power_exp.n.size(), phi.power_exp_tau.n.size());
        REQUIRE(phi.generic_terms.size() + phi.power_exp.n.size() + phi.power_exp_tau.n.size() == phi.elements.size());
        // Classification: a term wrongly sent to the kernel gives wrong values (caught below), one
        // wrongly left generic only loses speed -- this catches that.
        CHECK(phi.generic_terms.size() == gf.generic_terms);

        using fcn_t = std::function<mcx::MultiComplex<double>(const std::vector<mcx::MultiComplex<double>>&)>;
        const fcn_t f = [&phi](const std::vector<mcx::MultiComplex<double>>& x) { return phi.one_mcx(x.at(0), x.at(1)); };

        for (double tau : {0.5, 1.0, 1.3974358974358974, 2.5}) {
            for (double delta : {1e-3, 0.05, 0.5, 1.0, 2.0, 3.0}) {
                HelmholtzDerivatives got;
                phi.all(tau, delta, got);
                for (const Field& fd : fields) {
                    // diff_mcxN needs at least one derivative (order 0 gives a one-coefficient number it cannot index).
                    const double ref = (fd.ntau + fd.ndelta == 0)
                                         ? phi.one_mcx(tau, delta).real()
                                         : mcx::diff_mcxN(f, std::vector<double>{tau, delta}, std::vector<int>{fd.ntau, fd.ndelta});
                    const auto g = static_cast<double>(got.*fd.member);
                    const double S = piece_scale(phi, tau, delta, fd.ntau, fd.ndelta);
                    CAPTURE(tau, delta, fd.name, g, ref, S);
                    REQUIRE(std::isfinite(g));
                    REQUIRE(std::isfinite(ref));
                    REQUIRE(std::isfinite(S));
                    // A few eps of the piece size covers rounding in either evaluation (written so a NaN fails).
                    CHECK(std::abs(g - ref) <= 1e-12 * std::abs(ref) + 1e-15 * S);
                }
            }
        }
    }
}

TEST_CASE("Generalized-exponential alphar derivatives at low delta match 50-digit references", "[helmholtz][genexp]") {
    // 7 fluids + 3 departure functions, 4 points each (gen_genexp_reference.py): a short table fails here.
    REQUIRE(anchors.size() == 40);
    for (const Anchor& a : anchors) {
        ResidualHelmholtzGeneralizedExponential phi = a.departure ? genexp_of_departure(a.name) : genexp_of(a.name);
        ResidualHelmholtzGeneralizedExponential phi_abs = with_abs_n(phi);
        HelmholtzDerivatives got, mag;
        phi.all(a.tau, a.delta, got);
        phi_abs.all(a.tau, a.delta, mag);
        for (std::size_t q = 0; q < fields.size(); ++q) {
            const Field& fd = fields.at(q);
            const auto g = static_cast<double>(got.*fd.member);
            const auto m = static_cast<double>(mag.*fd.member);
            const double ref = a.value.at(q);
            CAPTURE(a.name, a.tau, a.delta, fd.name, g, ref, m);
            CHECK(close(g, ref, m));
        }
    }
}

TEST_CASE("Generalized-exponential delta-only path matches all() on the precomputed kernel", "[helmholtz][genexp][deltaonly]") {
    // Same tolerance as the reference tests: the DeltaOnly and full instantiations are separately
    // compiled and may contract FMAs differently (COO-182), and at delta = 1e-3 the third and fourth
    // delta-sums cancel, so a pure relative tolerance could flake near a zero crossing.
    for (const std::string fluid : {"R134a", "R125", "Methanol", "Water"}) {
        ResidualHelmholtzGeneralizedExponential phi = genexp_of(fluid);
        ResidualHelmholtzGeneralizedExponential phi_abs = with_abs_n(phi);
        for (double tau : {0.7, 1.6}) {
            for (double delta : {1e-3, 0.4, 2.2}) {
                HelmholtzDerivatives full, donly, mag;
                phi.all(tau, delta, full);
                phi.all_deltaonly(tau, delta, donly);
                phi_abs.all(tau, delta, mag);
                CAPTURE(fluid, tau, delta);
                for (const Field& fd : fields) {
                    if (fd.ntau != 0) continue;
                    const auto a = static_cast<double>(full.*fd.member);
                    const auto b = static_cast<double>(donly.*fd.member);
                    const auto m = static_cast<double>(mag.*fd.member);
                    CAPTURE(fd.name, a, b, m);
                    CHECK(close(b, a, m));
                }
            }
        }
    }
}

// Terms added after finish() must not be lost: add_* clears `finished`, so the next all() rebuilds.
TEST_CASE("Generalized-exponential kernel picks up terms added after finish()", "[helmholtz][genexp]") {
    ResidualHelmholtzGeneralizedExponential phi;
    phi.add_Power({0.5}, {1}, {0.25}, {0});
    phi.finish();
    HelmholtzDerivatives one;
    phi.all(1.2, 0.8, one);
    phi.add_Power({0.3}, {2}, {1.5}, {1});  // after finish()
    HelmholtzDerivatives two;
    phi.all(1.2, 0.8, two);
    const double expected = 0.5 * 0.8 * std::pow(1.2, 0.25) + 0.3 * 0.8 * 0.8 * std::pow(1.2, 1.5) * std::exp(-0.8);
    CHECK(std::abs(static_cast<double>(two.alphar) - expected) <= 1e-15 * std::abs(expected));
    CHECK(static_cast<double>(two.alphar) != static_cast<double>(one.alphar));
}

// Timing harness, hidden.  ./CatchTestRunner "[genexp_bench]"
TEST_CASE("Generalized-exponential all() timing", "[genexp_bench][.]") {
    for (const std::string fluid : {"Water", "R134a", "Methane", "CarbonDioxide", "n-Propane"}) {
        ResidualHelmholtzGeneralizedExponential phi = genexp_of(fluid);
        std::vector<std::pair<double, double>> pts;
        for (int i = 0; i < 40; ++i)
            for (int j = 0; j < 40; ++j)
                pts.emplace_back(0.5 + 2.5 * i / 39.0, 1e-3 + 3.5 * j / 39.0);
        auto time_it = [&](bool deltaonly) {
            double best = 1e300, sink = 0;
            for (int trial = 0; trial < 5; ++trial) {
                const auto t0 = std::chrono::steady_clock::now();
                for (int r = 0; r < 100; ++r)
                    for (const auto& p : pts) {
                        HelmholtzDerivatives D;
                        if (deltaonly)
                            phi.all_deltaonly(p.first, p.second, D);
                        else
                            phi.all(p.first, p.second, D);
                        sink += static_cast<double>(D.alphar + D.d4alphar_ddelta4);
                    }
                const double ns = std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / (100.0 * pts.size());
                best = std::min(best, ns);
            }
            CHECK(std::isfinite(sink));
            return best;
        };
        const double t_all = time_it(false), t_do = time_it(true);

        std::shared_ptr<AbstractState> AS(AbstractState::factory("HEOS", fluid));
        const double rhoc = AS->rhomolar_critical(), Tc = AS->T_critical();
        double best_upd = 1e300, sink = 0;
        for (int trial = 0; trial < 5; ++trial) {
            const auto t0 = std::chrono::steady_clock::now();
            const int n = 20000;
            for (int i = 0; i < n; ++i) {
                AS->update(DmolarT_INPUTS, rhoc * (0.5 + 1e-6 * i), 1.2 * Tc);
                sink += AS->p() + AS->hmolar() + AS->cpmolar();
            }
            best_upd = std::min(best_upd, std::chrono::duration<double, std::nano>(std::chrono::steady_clock::now() - t0).count() / n);
        }
        CHECK(std::isfinite(sink));
        // NOLINTNEXTLINE(cppcoreguidelines-pro-type-vararg) -- timing report of a hidden test
        std::printf("%-14s N=%2zu  all() %6.1f ns  all_deltaonly() %6.1f ns  update(DmolarT)+p+h+cp %7.1f ns\n", fluid.c_str(), phi.elements.size(),
                    t_all, t_do, best_upd);
    }
}

#endif

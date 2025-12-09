#include <gtest/gtest.h>

#include "poseidon/ecgfp5.h"

using poseidon::AffinePoint;
using poseidon::ECgFp5Point;
using poseidon::ECgFp5Scalar;
using poseidon::GoldilocksQuintic;

namespace {

GoldilocksQuintic Gq(const std::array<uint64_t, 5>& limbs) {
  return GoldilocksQuintic::FromUint64Array(limbs);
}

bool EqQuintic(const GoldilocksQuintic& v, const std::array<uint64_t, 5>& limbs) {
  return v == Gq(limbs);
}

ECgFp5Point MkPoint(const std::array<uint64_t, 5>& x, const std::array<uint64_t, 5>& z,
                    const std::array<uint64_t, 5>& u, const std::array<uint64_t, 5>& t) {
  return ECgFp5Point(Gq(x), Gq(z), Gq(u), Gq(t));
}

void ExpectPointEq(const ECgFp5Point& p, const std::array<uint64_t, 5>& x,
                   const std::array<uint64_t, 5>& z, const std::array<uint64_t, 5>& u,
                   const std::array<uint64_t, 5>& t) {
  EXPECT_TRUE(EqQuintic(p.x, x));
  EXPECT_TRUE(EqQuintic(p.z, z));
  EXPECT_TRUE(EqQuintic(p.u, u));
  EXPECT_TRUE(EqQuintic(p.t, t));
}

void PrintQuintic(const GoldilocksQuintic& v, const char* label) {
  auto limbs = v.limbs();
  std::cerr << label << ": [";
  for (size_t i = 0; i < limbs.size(); ++i) {
    std::cerr << limbs[i].canonical();
    if (i + 1 < limbs.size()) std::cerr << ", ";
  }
  std::cerr << "]\n";
}

std::array<GoldilocksQuintic, 8> TestVectors() {
  return {GoldilocksQuintic::Zero(),
          Gq({12539254003028696409ULL, 15524144070600887654ULL, 15092036948424041984ULL,
              11398871370327264211ULL, 10958391180505708567ULL}),
          Gq({11001943240060308920ULL, 17075173755187928434ULL, 3940989555384655766ULL,
              15017795574860011099ULL, 5548543797011402287ULL}),
          Gq({246872606398642312ULL, 4900963247917836450ULL, 7327006728177203977ULL,
              13945036888436667069ULL, 3062018119121328861ULL}),
          Gq({8058035104653144162ULL, 16041715455419993830ULL, 7448530016070824199ULL,
              11253639182222911208ULL, 6228757819849640866ULL}),
          Gq({10523134687509281194ULL, 11148711503117769087ULL, 9056499921957594891ULL,
              13016664454465495026ULL, 16494247923890248266ULL}),
          Gq({12173306542237620ULL, 6587231965341539782ULL, 17027985748515888117ULL,
              17194831817613584995ULL, 10056734072351459010ULL}),
          Gq({9420857400785992333ULL, 4695934009314206363ULL, 14471922162341187302ULL,
              13395190104221781928ULL, 16359223219913018041ULL})};
}

std::array<GoldilocksQuintic, 6> BadVectors() {
  return {Gq({13557832913345268708ULL, 15669280705791538619ULL, 8534654657267986396ULL,
              12533218303838131749ULL, 5058070698878426028ULL}),
          Gq({135036726621282077ULL, 17283229938160287622ULL, 13113167081889323961ULL,
              1653240450380825271ULL, 520025869628727862ULL}),
          Gq({6727960962624180771ULL, 17240764188796091916ULL, 3954717247028503753ULL,
              1002781561619501488ULL, 4295357288570643789ULL}),
          Gq({4578929270179684956ULL, 3866930513245945042ULL, 7662265318638150701ULL,
              9503686272550423634ULL, 12241691520798116285ULL}),
          Gq({16890297404904119082ULL, 6169724643582733633ULL, 9725973298012340311ULL,
              5977049210035183790ULL, 11379332130141664883ULL}),
          Gq({13777379982711219130ULL, 14715168412651470168ULL, 17942199593791635585ULL,
              6188824164976547520ULL, 15461469634034461986ULL})};
}

}  // namespace

TEST(ECgFp5PointTest, BasicOpsFromGoVectors) {
  auto vectors = TestVectors();
  auto bad = BadVectors();

  for (const auto& w : bad) {
    EXPECT_FALSE(poseidon::CanBeDecodedIntoPoint(w));
    auto dec = poseidon::Decode(w);
    EXPECT_FALSE(dec.second);
  }

  for (const auto& w : vectors) {
    EXPECT_TRUE(poseidon::CanBeDecodedIntoPoint(w));
  }

  auto p0 = poseidon::Decode(vectors[0]);
  auto p1 = poseidon::Decode(vectors[1]);
  auto p2 = poseidon::Decode(vectors[2]);
  auto p3 = poseidon::Decode(vectors[3]);
  auto p4 = poseidon::Decode(vectors[4]);
  auto p5 = poseidon::Decode(vectors[5]);
  auto p6 = poseidon::Decode(vectors[6]);
  auto p7 = poseidon::Decode(vectors[7]);

  ASSERT_TRUE(p0.second && p1.second && p2.second && p3.second && p4.second && p5.second &&
              p6.second && p7.second);

  EXPECT_TRUE(p0.first.IsNeutral());
  EXPECT_FALSE(p1.first.IsNeutral() || p2.first.IsNeutral() || p3.first.IsNeutral() ||
               p4.first.IsNeutral() || p5.first.IsNeutral() || p6.first.IsNeutral() ||
               p7.first.IsNeutral());

  EXPECT_TRUE(p0.first.Equals(p0.first));
  EXPECT_TRUE(p1.first.Equals(p1.first));
  EXPECT_FALSE(p0.first.Equals(p1.first));
  EXPECT_FALSE(p1.first.Equals(p0.first));
  EXPECT_FALSE(p1.first.Equals(p2.first));

  EXPECT_TRUE(p0.first.Encode() == vectors[0]);
  EXPECT_TRUE(p1.first.Encode() == vectors[1]);
  EXPECT_TRUE(p2.first.Encode() == vectors[2]);
  EXPECT_TRUE(p3.first.Encode() == vectors[3]);
  EXPECT_TRUE(p4.first.Encode() == vectors[4]);
  EXPECT_TRUE(p5.first.Encode() == vectors[5]);
  EXPECT_TRUE(p6.first.Encode() == vectors[6]);
  EXPECT_TRUE(p7.first.Encode() == vectors[7]);

  EXPECT_TRUE(p1.first.Add(p2.first).Encode() == vectors[3]);
  EXPECT_TRUE(p1.first.Add(p1.first).Encode() == vectors[4]);
  EXPECT_TRUE(p2.first.Double().Encode() == vectors[5]);
  EXPECT_TRUE(p1.first.Double().Add(p2.first).Encode() == vectors[6]);
  EXPECT_TRUE(p1.first.Add(p2.first).Add(p2.first).Encode() == vectors[7]);

  EXPECT_TRUE(p0.first.Double().Encode() == GoldilocksQuintic::Zero());
  EXPECT_TRUE(p0.first.Add(p0.first).Encode() == GoldilocksQuintic::Zero());
  EXPECT_TRUE(p0.first.Add(p1.first).Encode() == vectors[1]);
  EXPECT_TRUE(p1.first.Add(p0.first).Encode() == vectors[1]);

  for (uint32_t i = 0; i < 10; ++i) {
    ECgFp5Point q1 = p1.first;
    q1.SetMDouble(i);
    ECgFp5Point q2 = p1.first;
    for (uint32_t j = 0; j < i; ++j) {
      q2 = q2.Double();
    }
    EXPECT_TRUE(q1.Equals(q2));
  }

  AffinePoint p2_affine{p2.first.x * p2.first.z.inv_or_zero(),
                        p2.first.u * p2.first.t.inv_or_zero()};
  EXPECT_TRUE(p1.first.AddAffine(p2_affine).Equals(p1.first.Add(p2.first)));
}

TEST(ECgFp5PointTest, AddDoubleConsistency) {
  auto p = ECgFp5Point::Generator();
  auto q = p.Add(p);
  auto d = p.Double();
  EXPECT_TRUE(q.Equals(d));
}

TEST(ECgFp5PointTest, NeutralBehavior) {
  auto n = ECgFp5Point::Neutral();
  auto p = ECgFp5Point::Generator();
  EXPECT_TRUE(p.Add(n).Equals(p));
  EXPECT_TRUE(n.Add(p).Equals(p));
}

TEST(ECgFp5PointTest, ScalarMulBasic) {
  auto p = ECgFp5Point::Generator();
  auto two = poseidon::ECgFp5Scalar::Two();
  auto p2 = p.Mul(two);
  auto dbl = p.Double();
  EXPECT_TRUE(p2.Equals(dbl));
}

TEST(ECgFp5PointTest, EncodeMatchesGo) {
  auto point = MkPoint({8219099146870311261ULL, 1751466925979295147ULL, 7427996218561204331ULL,
                        5499363376829590386ULL, 17146362437196146248ULL},
                       {9697849239028047855ULL, 5846309906783017685ULL, 10545493423738651463ULL,
                        2054382452661947581ULL, 7470471124463677860ULL},
                       {2901139745109740356ULL, 15850005224840060392ULL, 3464972059371886732ULL,
                        15264046134718393739ULL, 9208307769190416697ULL},
                       {4691886900801030369ULL, 14793814721360336872ULL, 14452533794393275351ULL,
                        3652664841353278369ULL, 4894903405053011144ULL});
  auto encoded = point.Encode();
  std::array<uint64_t, 5> expected{11698180777452980608ULL, 17225201015770513568ULL,
                                   2048901991804183462ULL, 12372738397545947475ULL,
                                   13773458998102781339ULL};
  EXPECT_TRUE(EqQuintic(encoded, expected));
}

TEST(ECgFp5PointTest, AddMatchesGo) {
  auto a = MkPoint({6598630105941849408ULL, 1859688128646629097ULL, 17294281002801957241ULL,
                    14913942670710662913ULL, 10914775081841233526ULL},
                   {5768577777379827814ULL, 1670898087452303151ULL, 149395834104961848ULL,
                    10215820955974196778ULL, 12220782198555404872ULL},
                   {8222038236695704789ULL, 7213480445243459136ULL, 12261234501547702974ULL,
                    16991275954331307770ULL, 13268460265795104226ULL},
                   {13156365331881093743ULL, 1228071764139434927ULL, 12765463901361527883ULL,
                    708052950516284594ULL, 2091843551884526165ULL});
  auto b = MkPoint({12601734882931894875ULL, 8567855799503419472ULL, 10972305351681971938ULL,
                    10379631676278166937ULL, 14389591363895654229ULL},
                   {7813541982583063146ULL, 5326831614826269688ULL, 674248499729254112ULL,
                    6075985944329658642ULL, 4509699573536613779ULL},
                   {18059989919748409029ULL, 4197498098921379230ULL, 8619952860870967373ULL,
                    4771999616217997413ULL, 18075221430709764120ULL},
                   {14710659590503370792ULL, 13425914726164358056ULL, 15027060927285830507ULL,
                    17361235517359536873ULL, 1738580404337116326ULL});
  auto c = a.Add(b);
  ExpectPointEq(c,
                {2091129225269376836ULL, 9405624996184206232ULL, 3901502046808513894ULL,
                 17705383837126423407ULL, 9421907235969101682ULL},
                {5829667370837222420ULL, 11237187675958101957ULL, 1807194474973812009ULL,
                 15957008761806494676ULL, 16213732873017933964ULL},
                {17708743171457526148ULL, 7256550674326982355ULL, 4002326258245501339ULL,
                 5920160861215573533ULL, 6620019694807786845ULL},
                {8994820555257560065ULL, 3865139429644955984ULL, 222111198601608498ULL,
                 5080186348564946426ULL, 910404641634132272ULL});
}

TEST(ECgFp5PointTest, DoubleMatchesGo) {
  auto point = MkPoint({2091129225269376836ULL, 9405624996184206232ULL, 3901502046808513894ULL,
                        17705383837126423407ULL, 9421907235969101682ULL},
                       {5829667370837222420ULL, 11237187675958101957ULL, 1807194474973812009ULL,
                        15957008761806494676ULL, 16213732873017933964ULL},
                       {17708743171457526148ULL, 7256550674326982355ULL, 4002326258245501339ULL,
                        5920160861215573533ULL, 6620019694807786845ULL},
                       {8994820555257560065ULL, 3865139429644955984ULL, 222111198601608498ULL,
                        5080186348564946426ULL, 910404641634132272ULL});
  point.SetDouble();
  ExpectPointEq(point,
                {17841786997947248136ULL, 6795260826091178564ULL, 17040031878202156690ULL,
                 17452087436690889171ULL, 3812897545652133031ULL},
                {11020726505488657009ULL, 1091762938184204841ULL, 4410430720558219763ULL,
                 4363379995258938087ULL, 13994951776877072532ULL},
                {9442293568698796309ULL, 11629160327398360345ULL, 1740514571594869537ULL,
                 1168842489343203981ULL, 5537908027019165338ULL},
                {14684689082562511355ULL, 9795998745315395469ULL, 11643703245601798489ULL,
                 9164627329631566444ULL, 14463660178939261073ULL});
}

TEST(ECgFp5PointTest, MDoubleMatchesGo) {
  auto point = MkPoint({2091129225269376836ULL, 9405624996184206232ULL, 3901502046808513894ULL,
                        17705383837126423407ULL, 9421907235969101682ULL},
                       {5829667370837222420ULL, 11237187675958101957ULL, 1807194474973812009ULL,
                        15957008761806494676ULL, 16213732873017933964ULL},
                       {17708743171457526148ULL, 7256550674326982355ULL, 4002326258245501339ULL,
                        5920160861215573533ULL, 6620019694807786845ULL},
                       {8994820555257560065ULL, 3865139429644955984ULL, 222111198601608498ULL,
                        5080186348564946426ULL, 910404641634132272ULL});
  point.SetMDouble(35);
  ExpectPointEq(point,
                {5913227576680434070ULL, 7982325190863789325ULL, 996872074809285515ULL,
                 13250982632111464330ULL, 12283818425722177845ULL},
                {11109298682748378964ULL, 10740549672355474144ULL, 8575099619865922741ULL,
                 7569981484002838575ULL, 8334331076253814622ULL},
                {2081907484718321711ULL, 2871920152785433924ULL, 16079876071712475691ULL,
                 12304725828108396137ULL, 5091453661983356959ULL},
                {16573251802693900474ULL, 18328109793157914401ULL, 5893679867263862011ULL,
                 8243272292726266031ULL, 9080497760919830159ULL});
}

TEST(ECgFp5PointTest, ToAffineAndLookupMatchesGo) {
  auto point = MkPoint({6641938805100417611ULL, 4637251792794046952ULL, 9680215716198734904ULL,
                        7124887799004433445ULL, 3695446893682682870ULL},
                       {1, 0, 0, 0, 0}, {1, 0, 0, 0, 0},
                       {12539254003028696409ULL, 15524144070600887654ULL, 15092036948424041984ULL,
                        11398871370327264211ULL, 10958391180505708567ULL});

  std::vector<ECgFp5Point> tab1(8);
  tab1[0] = point.Double();
  for (size_t i = 1; i < tab1.size(); ++i) tab1[i] = tab1[0].Add(tab1[i - 1]);

  auto tab2 = BatchToAffine(tab1);
  for (size_t i = 0; i < tab1.size(); ++i) {
    EXPECT_TRUE(tab1[i].x == tab2[i].x * tab1[i].z);
    EXPECT_TRUE(tab1[i].u == tab2[i].u * tab1[i].t);
  }

  auto win = BatchToAffine(tab1);
  auto p1Affine = Lookup(win, 72);
  EXPECT_TRUE(p1Affine.x.is_zero());
  EXPECT_TRUE(p1Affine.u.is_zero());

  for (int i = 1; i <= 8; ++i) {
    auto p2Affine = Lookup(win, i);
    EXPECT_TRUE(tab1[static_cast<size_t>(i - 1)].x == p2Affine.x * tab1[i - 1].z);
    EXPECT_TRUE(tab1[static_cast<size_t>(i - 1)].u == p2Affine.u * tab1[i - 1].t);

    auto p3Affine = Lookup(win, -i);
    EXPECT_TRUE(tab1[static_cast<size_t>(i - 1)].x == p3Affine.x * tab1[i - 1].z);
    EXPECT_TRUE(tab1[static_cast<size_t>(i - 1)].u == p3Affine.u * tab1[i - 1].t.neg());
  }
}

TEST(ECgFp5PointTest, ScalarMulMatchesGo) {
  auto p1 = MkPoint({16818074783491816710ULL, 5830279414330569119ULL, 3449083115922675783ULL,
                     1268145320872323641ULL, 12614816166275380125ULL},
                    {1, 0, 0, 0, 0}, {1, 0, 0, 0, 0},
                    {7534507442095725921ULL, 16658460051907528927ULL, 12417574136563175256ULL,
                     2750788641759288856ULL, 620002843272906439ULL});

  ECgFp5Scalar s(std::array<uint64_t, 5>{996458928865875995ULL, 7368213710557165165ULL,
                                         8553572641065079816ULL, 15282443801767955752ULL,
                                         251150557732720826ULL});

  auto r = p1.Mul(s);
  auto expected = MkPoint({16885333682092300432ULL, 5595343485914691669ULL, 13188593663496831978ULL,
                           10414629856394645794ULL, 5668658507670629815ULL},
                          {1, 0, 0, 0, 0}, {1, 0, 0, 0, 0},
                          {9486104512504676657ULL, 14312981644741144668ULL, 5159846406177847664ULL,
                           15978863787033795628ULL, 3249948839313771192ULL});

  EXPECT_TRUE(r.Equals(expected));
}

// Im Prüflauf genügt für beide Rangrechnungen die geprüfte Ganzzahl.
// Negative Möbiuskoeffizienten werden durch Multiplikation skaliert.
#pragma once
#include "../../marke/rangzahl.hpp"
inline Z& operator<<=(Z& z,int n) { return z=z<<n; }
inline bool operator!(Z z) { return z.x==0; }

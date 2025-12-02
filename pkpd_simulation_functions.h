#ifndef PKPD_SIMULATION
#define PKPD_SIMULATION

#include "general_functions.h"
#include "pkpd_simulation_functions.h"
#include "globals.h" 

#include "pkpd_artemether.h"
#include "pkpd_artesunate.h"
#include "pkpd_dha.h"

#include "pkpd_adq.h"
#include "pkpd_lum.h"
#include "pkpd_ppq.h" 

class pkpd_simulation
{
public:
    void simulate_ACT_PKPD_DHA();
    void simulate_ACT_PKPD_LUM();

    void simulate_ACT_PKPD_AL();
    void simulate_ACT_PKPD_DHA_PPQ();
    void simulate_ACT_PKPD_AS_AQ();
};

#endif // PKPD_SIMULATION
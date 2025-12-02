#include "general_functions.h"
#include "pkpd_simulation_functions.h"
#include "globals.h"

#include "pkpd_artemether.h"
#include "pkpd_artesunate.h"
#include "pkpd_dha.h"

#include "pkpd_adq.h"
#include "pkpd_lum.h"
#include "pkpd_ppq.h" 

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <gsl/gsl_rng.h> // random number generators from Gnu Scientific Library
#include <gsl/gsl_cdf.h>
#include <gsl/gsl_randist.h>
#include <iostream>
#include <random>
#include <string>
#include <string>

// Creating a general functions object to use its methods
general_functions general_func;

void pkpd_simulation::simulate_ACT_PKPD_DHA() {
    fprintf(stdout, "PID,HOUR,COMP2CONC_DHA,PARASITEDENSITY\n" );
    fprintf(stderr, "\n");
    // pi is patient index
    for(int pi=0; pi < G_CLO_N; pi++)
    {
        auto dyn = new pkpd_dha;
        
        dyn->set_parasitaemia( 20000.0 );    

        dyn->rng = G_RNG;    
        dyn->patient_age = G_CLO_AGE;
        dyn->patient_weight = G_CLO_WEIGHT;

        dyn->initialize_pkpd_dha_object();                              // NOTE parasitaemia must be set before initializing parameters
    
        t0=0.0;
        t1=maximum_enforced_stepsize;
        double stepsize_PMF = pow( G_CLO_PMF, 1.0 / (48.0/maximum_enforced_stepsize) );

        //BEGIN - INTEGRATION
        while( t0 < 168.0*4.0 )
        {
            if( dyn->doses_still_remain_to_be_taken )
            {
                if( dyn->we_are_past_a_dosing_time(t0) )   
                {
                    dyn->give_next_dose_to_patient(1.0);    // 1.0 means the full dose is given
                                                            // if no dose remains to be given, function does nothing
                }
            }
            dyn->predict(t0, t1);

            // after integrating the differential equations in the predict function above,
            // we need to ---- GROW THE PARASITES ---- for half-an-hour (i.e the maximum_enforced_stepsize)   
            dyn->y0[ dyn->dim - 1 ] *= stepsize_PMF; 

            t0 += maximum_enforced_stepsize; t1 += maximum_enforced_stepsize;
        }
        //END - INTEGRATION 

        general_func.output_results_monotherapy_dha(pi, dyn);
        delete dyn;
    }

    fprintf(stderr, "\n");
}

void pkpd_simulation::simulate_ACT_PKPD_LUM() {
    fprintf(stdout, "PID,HOUR,COMP2CONC_LUM,PARASITEDENSITY\n" );
    fprintf(stderr, "\n");
    // pi is patient index
    for(int pi=0; pi < G_CLO_N; pi++)
    {
        auto dyn = new pkpd_lum();
        dyn->set_parasitaemia( 20000.0 );    
        dyn->parasites_per_ul_at_first_lum_dose = 1000.0;   // YOU MUST DO THIS SEPARATELY because the parasitaemia level "at first
                                                            // lum dose" is a special quantity that affects the lum absorption

        dyn->rng = G_RNG;    
        dyn->patient_age = G_CLO_AGE;
        dyn->patient_weight = G_CLO_WEIGHT;
        dyn->initialize_pkpd_lum_object();                                  // NB: parasitaemia must be set before initializing parameters
    
        t0=0.0;
        t1=maximum_enforced_stepsize;
        double stepsize_PMF = pow( G_CLO_PMF, 1.0 / (48.0/maximum_enforced_stepsize) );

        //BEGIN - INTEGRATION
        while( t0 < 168.0*4.0 )
        {
            if( dyn->doses_still_remain_to_be_taken )
            {
                if( dyn->we_are_past_a_dosing_time(t0) )   
                {
                    dyn->give_next_dose_to_patient(1.0);    // 1.0 means the full dose is given
                                                            // if no dose remains to be given, function does nothing
                }
            }
            dyn->predict(t0, t1);

            // after integrating the differential equations in the predict function above,
            // we need to ---- GROW THE PARASITES ---- for half-an-hour (i.e the maximum_enforced_stepsize)   
            dyn->y0[ dyn->dim - 1 ] *= stepsize_PMF; 

            t0 += maximum_enforced_stepsize; t1 += maximum_enforced_stepsize;
        }
        //END - INTEGRATION 
        general_func.output_results_monotherapy_lum(pi, dyn);
        delete dyn;
    }

    fprintf(stderr, "\n");
}

// Simulation code for ACT PK/PD with Artemether-Lumefantrine
void pkpd_simulation::simulate_ACT_PKPD_AL(){
    fprintf(stdout, "PID,HOUR,COMP2CONC_ARTEMETHER,COMP2CONC_LUM,PARASITEDENSITY\n" );
    fprintf(stderr, "\n");

    // pi is patient index
    for(int pi=0; pi < G_CLO_N; pi++)
    {
        // Creating artemether and lumefantrine objects for patient
        auto dyn1 = new pkpd_artemether();
        auto dyn2 = new pkpd_lum();

        //Drawing parasitaemia from a uniform distribution

        // double min_patient_parasitaemia_log10 = log10(2000); // Minimum parasitaemia
        // double max_patient_parasitaemia_log10 = log10(200000); // Maximum parasitaemia
        //double max_patient_parasitaemia_log10 = log10(450000);
        //std::uniform_real_distribution<> patient_parasitaemia_distribution_log10(min_patient_parasitaemia_log10, max_patient_parasitaemia_log10);   
        
        // double random_patient_parasitaemia_log10 = patient_parasitaemia_distribution_log10(G_RNG_CPP);
        // double scaled_patient_parasitaemia = pow(10.0, random_patient_parasitaemia_log10); // Convert back to original scale
        // double final_random_patient_parasitaemia = floor(scaled_patient_parasitaemia);     // Round to the lowest integer
        
        //std::cout << random_patient_parasitaemia_value << "\n";
        
        std::lognormal_distribution<double> random_patient_parasitaemia_lognormal(9.154,1);
        double random_patient_parasitaemia_value = random_patient_parasitaemia_lognormal(G_RNG_CPP);
        double final_random_patient_parasitaemia = floor(random_patient_parasitaemia_value);   
        //std::cout << final_random_patient_parasitaemia << "\n";  

        // Setting the initial parasitaemia for both artemether and lumefantrine
        //double final_random_patient_parasitaemia = 15800.0; // Setting a fixed parasitaemia for testing purposes
        dyn1->set_parasitaemia(final_random_patient_parasitaemia); // NOTE: you must set both of these to the same thing
        dyn2->set_parasitaemia(final_random_patient_parasitaemia);   
        
        // Also recording the initial parasitemia to calculate intial parasitemia effect on F
        dyn2->parasites_per_ul_at_first_lum_dose = final_random_patient_parasitaemia;   // NOTE YOU MUST DO THIS SEPARATELY because the parasitaemia level "at first
                                                                                        // lum dose" is a special quantity that affects the lum absorption

        // Setting up the random number generator and patient characteristics for dyn1 artemether
        dyn1->rng = G_RNG;
        dyn1->patient_id = pi;
        dyn1->patient_age = G_CLO_AGE;
        dyn1->patient_weight = G_CLO_WEIGHT;
        dyn1-> patient_blood_volume = (dyn1->patient_weight * 70.0 * 1000.0);     // Units: microliters
                                                                                    // Drug concentration used to calculate the instantaneous killing rate is in mg/L                                                              al compartment is in mg/microliter
                                                                                    // Drug concentration in output in ng/microliter
        dyn1->pdparam_n = G_CLO_HILL_COEFF_ARTEMETHER;                                             
        dyn1->pdparam_EC50 = G_CLO_EC50_ARTEMETHER;
        dyn1->pdparam_Pmax = G_CLO_PMAX_ARTEMETHER;
        dyn1->initialize_pkpd_artemether_object();

        // Setting up the random number generator and patient characteristics for dyn2 lumefantrine
        dyn2->rng = G_RNG;  
        dyn2->patient_id = pi; 
        dyn2->patient_age = G_CLO_AGE;
        dyn2->patient_weight = G_CLO_WEIGHT;
        dyn2-> patient_blood_volume = (dyn2->patient_weight * 70.0 * 1000.0);     // Units: microliters
                                                                                    // Drug concentration used to calculate the instantaneous killing rate is in mg/L 
                                                                                    // Drug concentration in output in ng/microliter               
        dyn2->pdparam_n = G_CLO_HILL_COEFF_LUM;
        dyn2->pdparam_EC50 = G_CLO_EC50_LUM;
        dyn2->pdparam_Pmax = G_CLO_PMAX_LUM;
        dyn2->initialize_pkpd_lum_object();    // NB: parasitaemia must be set before initializing parameters

        t0=0.0;
        t1=maximum_enforced_stepsize;    // normally set to 0.5 hours


        //BEGIN - INTEGRATION
        while( t0 < 168.0*4.0 ) // 672 hours or 28 days
        {

            // ---- first, calculate artemisinin clearance and killing over a 30-minute period (maximum_enforced_stepsize)
            if( dyn1->doses_still_remain_to_be_taken )
            {
                if( dyn1->we_are_past_a_dosing_time(t0) )   
                {
                    dyn1->give_next_dose_to_patient(1.0);  // 1.0 means the full dose is given
                                                            // if no dose remains to be given, function does nothing
                }
            }
            dyn1->predict(t0, t1);

            // now that we have killed some parasites with the art component of the therapy, we need to
            // adjust the parasite density in the lum object (dyn2) so that it matches the parasite density
            // in the artemether object (dyn1)
            dyn2->y0[ dyn2->dim - 1 ] = dyn1->y0[ dyn1->dim - 1 ];


            // ---- then, calculate lumefantrine clearance and killing over a 30-minute period (maximum_enforced_stepsize)
            if( dyn2->doses_still_remain_to_be_taken )
            {
                if( dyn2->we_are_past_a_dosing_time(t0) )   
                {
                    dyn2->give_next_dose_to_patient(1.0);   // 1.0 means the full dose is given
                                                            // if no dose remains to be given, function does nothing
                }
            }
            dyn2->predict(t0, t1);

            // now that we have killed some parasites with the lum component of the therapy, we need to
            // adjust the parasite density in the art object (dyn1) so that it matches the parasite density
            // in the lum object (dyn2)
            dyn1->y0[ dyn1->dim - 1 ] = dyn2->y0[ dyn2->dim - 1 ];

            // Decided to go with value after testing with 10^-4, 10^-5, 10^-7 // May 09 2025
    
            if (dyn1->y0[dyn1 -> dim -1] <= pow(10.0, -5.0))
            {
                dyn1->y0[dyn1 -> dim -1] = 0.0;
            }
            
            if (dyn2->y0[dyn2 -> dim -1] <= pow(10.0, -5.0))
            {
                dyn2->y0[dyn2 -> dim -1] = 0.0;
            }

            // after integrating the differential equations in the predict functions above,
            // we need to ---- GROW THE PARASITES ---- for half-an-hour (i.e the maximum_enforced_stepsize)   
            
            // this is the PMF adjusted to the 30-minute stepsize with density dependence     
            if (true)
            {
                double dd_factor = 1.0 / ( 1.0 + ( dyn1->y0[ dyn1->dim - 1 ] / G_DENSITY_50 ) );
                double dd_48hr_PMF = G_CLO_PMF * dd_factor;
                double dd_stepsize_PMF = pow( dd_48hr_PMF, 1.0 / (48.0/maximum_enforced_stepsize) );

                dyn1->y0[ dyn1->dim - 1 ] *= dd_stepsize_PMF;
                dyn2->y0[ dyn2->dim - 1 ] *= dd_stepsize_PMF; 
            }

            t0 += maximum_enforced_stepsize; t1 += maximum_enforced_stepsize;
            
        }
        //END - INTEGRATION 
        
        general_func.output_results_combination_AL(pi, dyn1, dyn2);
        delete dyn1;
        delete dyn2;
    }
    fprintf(stderr, "\n");
}

void pkpd_simulation::simulate_ACT_PKPD_DHA_PPQ() {
    fprintf(stdout, "PID,HOUR,COMP2CONC_DHA,COMP2CONC_PPQ,PARASITEDENSITY\n" );
    fprintf(stderr, "\n");

    // pi is patient index
    for(int pi=0; pi < G_CLO_N; pi++)
    {

        // Creating artemether and lumefantrine objects for patient

        auto dyn1 = new pkpd_dha();
        auto dyn2 = new pkpd_ppq();

        //Drawing parasitaemia from a lognormal distribution
        std::lognormal_distribution<double> random_patient_parasitaemia_lognormal(9.154,1);
        double random_patient_parasitaemia_value = random_patient_parasitaemia_lognormal(G_RNG_CPP);
        double final_random_patient_parasitaemia = floor(random_patient_parasitaemia_value);   
        //std::cout << final_random_patient_parasitaemia << "\n";  

        //Drawing parasitaemia from a uniform distribution

        //double min_patient_parasitaemia_log10 = log10(2000); // Minimum parasitaemia
        //double max_patient_parasitaemia_log10 = log10(200000); // Maximum parasitaemia
        //std::uniform_real_distribution<> patient_parasitaemia_distribution_log10(min_patient_parasitaemia_log10, max_patient_parasitaemia_log10);   
        //double random_patient_parasitaemia_log10 = patient_parasitaemia_distribution_log10(G_RNG_CPP);
        //double scaled_patient_parasitaemia = pow(10.0, random_patient_parasitaemia_log10); // Convert back to original scale
        //double final_random_patient_parasitaemia = floor(scaled_patient_parasitaemia);     // Round to the lowest integer
        //std::cout << final_random_patient_parasitaemia << "\n"; 

        // Setting the initial parasitaemia for both dha and ppq

        dyn1->set_parasitaemia(final_random_patient_parasitaemia); // NOTE: you must set both of these to the same thing
        dyn2->set_parasitaemia(final_random_patient_parasitaemia);   
        
        // Also recording the initial parasitemia to calculate intial parasitemia effect on F
        // Setting up the random number generator and patient characteristics for dyn1 artemether
        dyn1->rng = G_RNG;
        dyn1->patient_id = pi;
        dyn1->patient_age = G_CLO_AGE;
        dyn1->patient_weight = G_CLO_WEIGHT;
        dyn1-> patient_blood_volume = (dyn1->patient_weight * 70.0 * 1000.0);     // Units: microliters
                                                                                    // Drug concentration used to calculate the instantaneous killing rate is in mg/L                                                              al compartment is in mg/microliter
                                                                                    // Drug concentration in output in ng/microliter
        dyn1->pdparam_n = G_CLO_HILL_COEFF_DHA;
        dyn1->pdparam_EC50 = G_CLO_EC50_DHA;
        dyn1->pdparam_Pmax = G_CLO_PMAX_DHA;
        dyn1->initialize_pkpd_dha_object();

        // Setting up the random number generator and patient characteristics for dyn2 lumefantrine
        dyn2->rng = G_RNG;  
        dyn2->patient_id = pi; 
        dyn2->patient_age = G_CLO_AGE;
        dyn2->patient_weight = G_CLO_WEIGHT;
        dyn2-> patient_blood_volume = (dyn2->patient_weight * 70.0 * 1000.0);     // Units: microliters
                                                                                    // Drug concentration used to calculate the instantaneous killing rate is in mg/L 
                                                                                    // Drug concentration in output in ng/microliter               
        dyn2->pdparam_n = G_CLO_HILL_COEFF_PPQ;
        dyn2->pdparam_EC50 = G_CLO_EC50_PPQ;
        dyn2->pdparam_Pmax = G_CLO_PMAX_PPQ;
        dyn2->initialize_pkpd_ppq_object();                                           // NB: parasitaemia must be set before initializing parameters

        t0=0.0;
        t1=maximum_enforced_stepsize;    // normally set to 0.5 hours
    

        //BEGIN - INTEGRATION
        while( t0 < 168.0*4.0 ) // 672 hours or 28 days
        {

            // ---- first, calculate artemisinin clearance and killing over a 30-minute period (maximum_enforced_stepsize)
            if( dyn1->doses_still_remain_to_be_taken )
            {
                if( dyn1->we_are_past_a_dosing_time(t0) )   
                {
                    dyn1->give_next_dose_to_patient(1.0);  // 1.0 means the full dose is given
                                                            // if no dose remains to be given, function does nothing
                }
            }
            dyn1->predict(t0, t1);

            // now that we have killed some parasites with the dha component of the therapy, we need to
            // adjust the parasite density in the ppq object (dyn2) so that it matches the parasite density
            // in the artemether object (dyn1)
            dyn2->y0[ dyn2->dim - 1 ] = dyn1->y0[ dyn1->dim - 1 ];


            // ---- then, calculate ppq clearance and killing over a 30-minute period (maximum_enforced_stepsize)
            if( dyn2->doses_still_remain_to_be_taken )
            {
                if( dyn2->we_are_past_a_dosing_time(t0) )   
                {
                    dyn2->give_next_dose_to_patient(1.0);   // 1.0 means the full dose is given
                                                            // if no dose remains to be given, function does nothing
                }
            }
            dyn2->predict(t0, t1);

            // now that we have killed some parasites with the ppq component of the therapy, we need to
            // adjust the parasite density in the art object (dyn1) so that it matches the parasite density
            // in the lum object (dyn2)
            dyn1->y0[ dyn1->dim - 1 ] = dyn2->y0[ dyn2->dim - 1 ];

            // Decided to go with value after testing with 10^-4, 10^-5, 10^-7 // May 09 2025
    
            if (dyn1->y0[dyn1 -> dim -1] <= pow(10.0, -5.0))
            {
                dyn1->y0[dyn1 -> dim -1] = 0.0;
            }
            
            if (dyn2->y0[dyn2 -> dim -1] <= pow(10.0, -5.0))
            {
                dyn2->y0[dyn2 -> dim -1] = 0.0;
            }

            // after integrating the differential equations in the predict functions above,
            // we need to ---- GROW THE PARASITES ---- for half-an-hour (i.e the maximum_enforced_stepsize)   
            
            // this is the PMF adjusted to the 30-minute stepsize with density dependence     
            if (true)
            {
                double dd_factor = 1.0 / ( 1.0 + ( dyn1->y0[ dyn1->dim - 1 ] / G_DENSITY_50 ) );
                double dd_48hr_PMF = G_CLO_PMF * dd_factor;
                double dd_stepsize_PMF = pow( dd_48hr_PMF, 1.0 / (48.0/maximum_enforced_stepsize) );

                dyn1->y0[ dyn1->dim - 1 ] *= dd_stepsize_PMF;
                dyn2->y0[ dyn2->dim - 1 ] *= dd_stepsize_PMF; 
            }

            t0 += maximum_enforced_stepsize; t1 += maximum_enforced_stepsize;
            
        }
        //END - INTEGRATION 
        
        general_func.output_results_combination_DHA_PPQ(pi, dyn1, dyn2);
        delete dyn1;
        delete dyn2;
    }
    fprintf(stderr, "\n");
}

void pkpd_simulation::simulate_ACT_PKPD_AS_AQ() {
    fprintf(stdout, "PID,HOUR,COMP2CONC_AS,COMP2CONC_AQ,COMP2CONC_DEAQ,PARASITEDENSITY\n" );
    fprintf(stderr, "\n");

    // pi is patient index
    for(int pi=0; pi < G_CLO_N; pi++)
    {

        // Creating artemether and lumefantrine objects for patient

        auto dyn1 = new pkpd_artesunate();
        auto dyn2 = new pkpd_adq();

        //Drawing parasitaemia from a lognormal distribution
        std::lognormal_distribution<double> random_patient_parasitaemia_lognormal(9.154,1);
        double random_patient_parasitaemia_value = random_patient_parasitaemia_lognormal(G_RNG_CPP);
        double final_random_patient_parasitaemia = floor(random_patient_parasitaemia_value);   

        // Setting the initial parasitaemia for both artesunate and amodiaquine

        dyn1->set_parasitaemia(final_random_patient_parasitaemia); 
        dyn2->set_parasitaemia(final_random_patient_parasitaemia);   
        
        // Also recording the initial parasitemia to calculate intial parasitemia effect on F
        // Setting up the random number generator and patient characteristics for dyn1 artesunate
        dyn1->rng = G_RNG;
        dyn1->patient_id = pi;
        dyn1->patient_age = G_CLO_AGE;
        dyn1->patient_weight = G_CLO_WEIGHT;
        dyn1-> patient_blood_volume = (dyn1->patient_weight * 70.0 * 1000.0);     // Units: microliters
                                                                                    // Drug concentration used to calculate the instantaneous killing rate is in mg/L                                                              al compartment is in mg/microliter
                                                                                    // Drug concentration in output in ng/microliter
        dyn1->pdparam_n = G_CLO_HILL_COEFF_ARTESUNATE;
        dyn1->pdparam_EC50 = G_CLO_EC50_ARTESUNATE;
        dyn1->pdparam_Pmax = G_CLO_PMAX_ARTESUNATE;
        dyn1->initialize_pkpd_artesunate_object();

        // Setting up the random number generator and patient characteristics for dyn2 amodiaquine
        dyn2->rng = G_RNG;  
        dyn2->patient_id = pi; 
        dyn2->patient_age = G_CLO_AGE;
        dyn2->patient_weight = G_CLO_WEIGHT;
        dyn2-> patient_blood_volume = (dyn2->patient_weight * 70.0 * 1000.0);     // Units: microliters
                                                                                    // Drug concentration used to calculate the instantaneous killing rate is in mg/L 
                                                                                    // Drug concentration in output in ng/microliter               
        dyn2->pdparam_n = G_CLO_HILL_COEFF_AQ;
        dyn2->pdparam_EC50 = G_CLO_EC50_AQ;
        dyn2->pdparam_Pmax = G_CLO_PMAX_AQ;
        dyn2->initialize_pkpd_adq_object();                                           // NB: parasitaemia must be set before initializing parameters

        t0=0.0;
        t1=maximum_enforced_stepsize;    // normally set to 0.5 hours
    

        //BEGIN - INTEGRATION
        while( t0 < 168.0*4.0 ) // 672 hours or 28 days
        {

            // ---- first, calculate artemisinin clearance and killing over a 30-minute period (maximum_enforced_stepsize)
            if( dyn1->doses_still_remain_to_be_taken )
            {
                if( dyn1->we_are_past_a_dosing_time(t0) )   
                {
                    dyn1->give_next_dose_to_patient(1.0);  // 1.0 means the full dose is given
                                                            // if no dose remains to be given, function does nothing
                }
            }
            dyn1->predict(t0, t1);

            // now that we have killed some parasites with the dha component of the therapy, we need to
            // adjust the parasite density in the ppq object (dyn2) so that it matches the parasite density
            // in the artemether object (dyn1)
            dyn2->y0[ dyn2->dim - 1 ] = dyn1->y0[ dyn1->dim - 1 ];


            // ---- then, calculate ppq clearance and killing over a 30-minute period (maximum_enforced_stepsize)
            if( dyn2->doses_still_remain_to_be_taken )
            {
                if( dyn2->we_are_past_a_dosing_time(t0) )   
                {
                    dyn2->give_next_dose_to_patient(1.0);   // 1.0 means the full dose is given
                                                            // if no dose remains to be given, function does nothing
                }
            }
            dyn2->predict(t0, t1);

            // now that we have killed some parasites with the ppq component of the therapy, we need to
            // adjust the parasite density in the art object (dyn1) so that it matches the parasite density
            // in the lum object (dyn2)
            dyn1->y0[ dyn1->dim - 1 ] = dyn2->y0[ dyn2->dim - 1 ];

            // Decided to go with value after testing with 10^-4, 10^-5, 10^-7 // May 09 2025
    
            if (dyn1->y0[dyn1 -> dim -1] <= pow(10.0, -5.0))
            {
                dyn1->y0[dyn1 -> dim -1] = 0.0;
            }
            
            if (dyn2->y0[dyn2 -> dim -1] <= pow(10.0, -5.0))
            {
                dyn2->y0[dyn2 -> dim -1] = 0.0;
            }

            // after integrating the differential equations in the predict functions above,
            // we need to ---- GROW THE PARASITES ---- for half-an-hour (i.e the maximum_enforced_stepsize)   
            
            // this is the PMF adjusted to the 30-minute stepsize with density dependence     
            if (true)
            {
                double dd_factor = 1.0 / ( 1.0 + ( dyn1->y0[ dyn1->dim - 1 ] / G_DENSITY_50 ) );
                double dd_48hr_PMF = G_CLO_PMF * dd_factor;
                double dd_stepsize_PMF = pow( dd_48hr_PMF, 1.0 / (48.0/maximum_enforced_stepsize) );

                dyn1->y0[ dyn1->dim - 1 ] *= dd_stepsize_PMF;
                dyn2->y0[ dyn2->dim - 1 ] *= dd_stepsize_PMF; 
            }

            t0 += maximum_enforced_stepsize; t1 += maximum_enforced_stepsize;
            
        }
        //END - INTEGRATION 
        
        general_func.output_results_combination_AS_AQ(pi, dyn1, dyn2);
        delete dyn1;
        delete dyn2;
    }
    fprintf(stderr, "\n");
}


/* ----- AGPL ------------------------------------------------------------------
 * Copyright (C) Peter Milbradt, 1996-2026

 * This file is part of Marina.

 * Marina is free software: you can redistribute it and/or modify              
 * it under the terms of the GNU Affero General Public License as               
 * published by the Free Software Foundation version 3.
 * 
 * Marina is distributed in the hope that it will be useful,                  
 * but WITHOUT ANY WARRANTY; without even the implied warranty of               
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the                
 * GNU Affero General Public License for more details.                          
 *                                                                              
 * You should have received a copy of the GNU Affero General Public License     
 * along with Marina.  If not, see <http://www.gnu.org/licenses/>.             
 *                                                                               
 * contact: milbradt@smileconsult.de                                        
 * smile consult GmbH                                                           
 * Schiffgraben 11                                                                 
 * 30159 Hannover, Germany 
 * 
 */
package de.smile.marina.fem.model.hydrodynamic.dim2;

import de.smile.marina.PhysicalParameters;
import de.smile.marina.fem.DOF;

/**
 * Fernandez-Luque and van Beck (1976)
 * Anpassung von Meyer-Peter Mueller fuer geringere Transporte
 * @author Peter Milbradt
 * @version 4.12.5
 */
public class BedLoad2DFernandezLuque_vanBeck_1976 implements BedLoad2DFormulation {
    /* Gueltigkeitsbereich 0.4mm < d50 < 29mm */

    private final static double dmin = 0.4E-3;

    @Override
    public String toString() {
        return "Fernandez-Luque and van Beck (1976)";
    }

    @Override
    public double[] getLoadVector(DOF dof) {

        CurrentModel2DData cmd = CurrentModel2DData.extract(dof);
        SedimentModel2DData smd = SedimentModel2DData.extract(dof);
        smd.bedload = 0.;
        smd.bedloadVector[0] = 0.;
        smd.bedloadVector[1] = 0.;

//          double C = 18.*Math.log(12.*d/cmd.ks);
//          double Cs = 18.*Math.log(12.*d/smd.d50);
//          double nue = C/Cs;

//        double CSF = smd.CSF; // variable
          double CSF = 0.047; // fest nach Meyer-Peter und Mueller (1948)

        // tau_extra ist wie bedDragCoeff * u eine kinematische Schubspannung [m^2/s^2] (vgl. tauB in CurrentModel2D)
        double sfx = (smd.bedDragCoeff * cmd.u * cmd.wlambda + smd.tau_bx_extra) * PhysicalParameters.RHO_WATER / ((PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) * PhysicalParameters.G * smd.d50);
        double sfy = (smd.bedDragCoeff * cmd.v * cmd.wlambda + smd.tau_by_extra) * PhysicalParameters.RHO_WATER / ((PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) * PhysicalParameters.G * smd.d50);

        double sf = Math.hypot(sfx, sfy);

        if (sf > CSF) {
            smd.bedload = 5.7 * Math.sqrt((PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER * PhysicalParameters.G * Math.pow(smd.d50, 3.) * Math.pow(sf - CSF, 3.));
            
            smd.bedload *= smd.lambda; // decreasing depending on not erodible bottom
            smd.bedload *= Math.min(1., Math.max(Math.max(0,smd.d50) / (4.*dmin),Math.max(0,smd.d50 - dmin/2.) / (2. * dmin))); // Abminderung auf Grund zu kleiner Koerner
        
            // die Begrenzung auf den morphologischen Zeitschritt (morphFactor) erfolgt zentral in SedimentModel2D.setBoundaryCondition
            smd.bedload = Math.min(cmd.cv * Math.max(0.,smd.zh - smd.z)*(1. - smd.porosity), smd.bedload);

            smd.bedloadVector[0] = smd.bedload * sfx / sf;
            smd.bedloadVector[1] = smd.bedload * sfy / sf;
        }

        return smd.bedloadVector;
    }
}

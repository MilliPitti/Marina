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
 * Wilson (1966)
 * Anpassung von Meyer-Peter Mueller fuer hohe Transporte
 * @author Peter Milbradt
 * @version 4.12.5
 */
public class BedLoad2DWilson_1966 implements BedLoad2DFormulation {

    @Override
    public String toString() {
        return "Wilson (1966)";
    }

    @Override
    public double[] getLoadVector(DOF dof) {

        CurrentModel2DData cmd = CurrentModel2DData.extract(dof);
        SedimentModel2DData smd = SedimentModel2DData.extract(dof);
        smd.bedload = 0.;
        smd.bedloadVector[0] = 0.;
        smd.bedloadVector[1] = 0.;

        // kein eigener Rutschterm: das Rutschen steiler Boeschungen wird zentral im SedimentModel2D
        // (gravitationeller Transport) fuer alle Transportformeln gerechnet
//          double C = 18.*Math.log(12.*d/cmd.ks);
//          double Cs = 18.*Math.log(12.*d/smd.d50);
//          double nue = C/Cs;

//        double CSF = smd.CSF; // variable
          double CSF = 0.047; // fest nach Meyer-Peter und Mueller (1948)

        // tau_extra ist wie bedDragCoeff * u eine kinematische Schubspannung [m^2/s^2] (vgl. tauB in CurrentModel2D)
        double sfx = (smd.bedDragCoeff * cmd.u * cmd.wlambda + smd.tau_bx_extra) * PhysicalParameters.RHO_WATER / ((PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) * PhysicalParameters.G * smd.d50);
        double sfy = (smd.bedDragCoeff * cmd.v * cmd.wlambda + smd.tau_by_extra) * PhysicalParameters.RHO_WATER / ((PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) * PhysicalParameters.G * smd.d50);

        sfx *= smd.lambda; // decreasing depending on not erodible bottom
        sfy *= smd.lambda; // decreasing depending on not erodible bottom

        double sf = Math.hypot(sfx, sfy);

        if (sf > CSF) {
            smd.bedload = 12. * Math.sqrt((PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER * PhysicalParameters.G * Math.pow(smd.d50, 3.) * Math.pow(sf - CSF, 3.)) * smd.lambda;
            // die Begrenzung auf den morphologischen Zeitschritt (morphFactor) erfolgt zentral in SedimentModel2D.setBoundaryCondition
            smd.bedload = Math.min(cmd.cv * Math.max(0.,smd.zh - smd.z)*(1. - smd.porosity), smd.bedload); // Peter 17.04.2012

            smd.bedloadVector[0] = smd.bedload * sfx / sf;
            smd.bedloadVector[1] = smd.bedload * sfy / sf;
        }

        return smd.bedloadVector;
    }
}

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
 * Komarova, N. L. and S. J. M. H. Hulscher (2000). Linear
 * instability mechanics for sand wave formation. J. of Fluid
 * Mechanics 413, 219?246.
 * 
 * @author Peter Milbradt
 * @version 4.12.4
 */
public class BedLoad2DKomarovaAndHulscher_2000 implements BedLoad2DFormulation {
    /* Gueltigkeitsbereich 0.4mm < d50 < 29mm */
    private final static double dmin = 0.4E-3;

    @Override
    public String toString() {
        return "KomarovaAndHulscher_2000";
    }

    @Override
    public double[] getLoadVector(DOF dof) {

        final double gamma = 1.;

        CurrentModel2DData cmd = CurrentModel2DData.extract(dof);
        SedimentModel2DData smd = SedimentModel2DData.extract(dof);
        smd.bedload = 0.;
        smd.bedloadVector[0] = 0.;
        smd.bedloadVector[1] = 0.;

        double tau = Math.hypot(cmd.tauBx, cmd.tauBy);

        if(tau > 1.E-6){
            smd.bedload = 8. * gamma * cmd.rho / PhysicalParameters.RHO_SEDIM /  PhysicalParameters.G * Math.sqrt(tau);

            smd.bedload *= smd.lambda; // decreasing depending on not erodible bottom
            smd.bedload *= Math.min(1., smd.d50/dmin); // Abminderung auf Grund zu kleiner Koerner
//
            // die Begrenzung auf den morphologischen Zeitschritt (morphFactor) erfolgt zentral in SedimentModel2D.setBoundaryCondition
            smd.bedload = Math.min(cmd.cv * Math.max(0.,smd.zh - smd.z)*(1. - smd.porosity), smd.bedload);

            smd.bedloadVector[0] = smd.bedload * cmd.tauBx;
            smd.bedloadVector[1] = smd.bedload * cmd.tauBy;
            smd.bedload = Math.hypot(smd.bedloadVector[0], smd.bedloadVector[1]);
        }

        return smd.bedloadVector;
    }
}

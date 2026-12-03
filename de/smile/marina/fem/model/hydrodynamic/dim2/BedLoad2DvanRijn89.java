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
 * @author Peter Milbradt
 * @version 4.12.4
 */
public class BedLoad2DvanRijn89 implements BedLoad2DFormulation {
    /* Gueltigkeitsbereich 0.2mm < d50 < 2mm */
    @Override
    public String toString() {
        return "van Rijn (1989) (based on CSF)";
    }

    @Override
    public double[] getLoadVector(DOF dof) {

        CurrentModel2DData cmd = CurrentModel2DData.extract(dof);
        SedimentModel2DData smd = SedimentModel2DData.extract(dof);
        smd.bedload = 0.0;
        smd.bedloadVector[0] = 0.;
        smd.bedloadVector[1] = 0.;

        double tbcr = smd.CSF * ((PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) * PhysicalParameters.G * smd.d50); // critical bottom shear stress auf der Basis des Critischen Shieldsparameter
        
        // Kornschubspannung nach van Rijn (1984): tau' = rho * g * (U / C')**2 mit dem Kornrauheits-Chezy-Beiwert
        // C' = 18 * log10(12 h / (3 d90)); die Formrauheit (Duenen) bewegt kein Korn und geht nicht in T ein.
        // d90 wie in BedLoad2DvanRijn84 durch dmax vertreten; Tiefe und C' begrenzt wie in CurrentModel2D.
        final double d90 = smd.dmax;
        final double chezyGrain = Math.max(5., 18. * Math.log10(12. * Math.max(0.1, cmd.totaldepth) / (3. * d90)));
        final double tbce = PhysicalParameters.RHO_WATER * PhysicalParameters.G * cmd.cv * cmd.cv / (chezyGrain * chezyGrain);
        // Richtung des Transportes: Sohlschubspannung des Modells (enthaelt die Ablenkung durch die Sekundaerstroemung)
        final double tauB = Math.hypot(cmd.tauBx, cmd.tauBy);

        if (tbce > tbcr && tauB > 0.) {
            final double Factor = PhysicalParameters.G * smd.d50 * (PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER;
            
            double t = (tbce - tbcr)/tbcr;
            if (t<.000001) t = .000001;
            if (t<3.)
                smd.bedload = smd.d50 * 0.053 * Math.sqrt(Factor) / Math.pow(smd.D, 0.3) * Math.pow(t, 2.1);
            else
                smd.bedload = smd.d50 * 0.1 * Math.sqrt(Factor) / Math.pow(smd.D, 0.3) * Math.pow(t, 1.5);

            smd.bedload *= smd.lambda; // decreasing depending on not erodible bottom
            // die Begrenzung auf den morphologischen Zeitschritt (morphFactor) erfolgt zentral in SedimentModel2D.setBoundaryCondition
            smd.bedload = Math.min(cmd.cv*Math.max(0.,smd.zh - smd.z)*(1. - smd.porosity), smd.bedload);
            
            // dirctional bed load
            smd.bedloadVector[0] = smd.bedload * cmd.tauBx / tauB;
            smd.bedloadVector[1] = smd.bedload * cmd.tauBy / tauB;
        }

        return smd.bedloadVector;
    }
}

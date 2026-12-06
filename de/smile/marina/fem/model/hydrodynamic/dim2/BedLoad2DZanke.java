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
import de.smile.math.Function;

/**
 * nach Zanke in Holz Lehrunterlagen
 *
 * @author Peter Milbradt
 * @version 4.12.5
 */
public class BedLoad2DZanke implements BedLoad2DFormulation {

    @Override
    public String toString() {
        return "Zanke (based on CSF)";
    }

    @Override
    public double[] getLoadVector(DOF dof) {

        CurrentModel2DData cmd = CurrentModel2DData.extract(dof);
        SedimentModel2DData smd = SedimentModel2DData.extract(dof);
        smd.bedload = 0.0;
        smd.bedloadVector[0] = 0.;
        smd.bedloadVector[1] = 0.;

        if (cmd.cv > CurrentModel2D.WATT / 10.) {

            double d = Math.max(CurrentModel2D.WATT, cmd.totaldepth);

            double CSF = smd.CSF; // Critical Shieldsfactor

            final double Factor = PhysicalParameters.G * smd.d50 * (PhysicalParameters.RHO_SEDIM - PhysicalParameters.RHO_WATER) / PhysicalParameters.RHO_WATER;

            // van Rijn
            // Chezy coefficient
            double Cs = 2.5 * PhysicalParameters.sqrtG * Math.log(4. * d / smd.d50 + 1.);
            if(Cs<0x1.0p-300)
                return smd.bedloadVector; // Peter 28.04.2019

            // Friction velocity
            final double uf = cmd.cv * PhysicalParameters.sqrtG / Cs;
            // Shields function of load particles: Betrag aus der Kornreibung nach Zanke, Richtung der Sohlschubspannung
            // inkl. Ablenkung durch die Sekundaerstroemung (tau_extra / bedDragCoeff = tan(delta) * |u| quer zur Stroemung)
            final double sf0 = (uf * uf) / Factor;
            final double ex = cmd.u + ((smd.bedDragCoeff > 0.) ? smd.tau_bx_extra / smd.bedDragCoeff : 0.);
            final double ey = cmd.v + ((smd.bedDragCoeff > 0.) ? smd.tau_by_extra / smd.bedDragCoeff : 0.);
            double sfx = sf0 * ex / cmd.cv;
            double sfy = sf0 * ey / cmd.cv;

            sfx *= Math.min(1., Math.max(0., smd.zh - smd.z) / (smd.d50 * 5.)); // decreasing depending on not erodible bottom // Peter 18.08.2010
            sfy *= Math.min(1., Math.max(0., smd.zh - smd.z) / (smd.d50 * 5.)); // decreasing depending on not erodible bottom // Peter 18.08.2010

            double sf = Math.hypot(sfx, sfy);

            if (sf > CSF) {
                smd.bedload = 1. / smd.porosity * 6.34 * 1.E-4 * ((sf - CSF) / Function.sqr(smd.wc)) * Math.pow(smd.D, 4.) * cmd.cv * smd.lambda;
                // die Begrenzung auf den morphologischen Zeitschritt (morphFactor) erfolgt zentral in SedimentModel2D.setBoundaryCondition
                smd.bedload = Math.min(cmd.cv * Math.max(0., smd.zh - smd.z) * (1. - smd.porosity), smd.bedload); // Peter 17.04.2012

                smd.bedloadVector[0] = smd.bedload * sfx / sf;
                smd.bedloadVector[1] = smd.bedload * sfy / sf;
            }
        }

        return smd.bedloadVector;
    }
}

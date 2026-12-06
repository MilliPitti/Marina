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

/**Van Rijn (1984, 1993) proposed a simplified formula for bed-load transport in current only conditions
 * and recalibrated using measured bed load transport data (Van Rijn 2007)
 * @author Peter Milbradt
 * @version 4.12.5
 */
public class BedLoad2DvanRijn2007 implements BedLoad2DFormulation {
    /* Gueltigkeitsbereich 0.2mm < d50 < 2mm */
    private final static double alpha=0.015;
    private final static double nue=1.5;
    @Override
    public String toString() {
        return "vanRijn2007";
    }

    @Override
    public double[] getLoadVector(DOF dof) {

        CurrentModel2DData cmd = CurrentModel2DData.extract(dof);
        SedimentModel2DData smd = SedimentModel2DData.extract(dof);
        smd.bedload = 0.0;
        smd.bedloadVector[0] = 0.;
        smd.bedloadVector[1] = 0.;

        if (cmd.totaldepth > CurrentModel2D.halfWATT) {
            final double totaldepth = Math.max(0.1, cmd.totaldepth);
            final double lambda = Math.min(1., Math.max(0.,smd.zh - smd.z)/smd.bound); // increasing factor depending on not erodible bottom
            // Bodenneigung
            // Verringerung der kritischen Schubspannung fuer Spontanerosion - Peter's Ansatz - bei nichterodierbaren Knoten erfolgt keine Verringerung
            final double factor = Math.max(0.,smd.innerFrictionAngle-(smd.bottomslope -1.))/smd.innerFrictionAngle*lambda + (1.-lambda);
            final double u_diff = cmd.cv - factor*SedimentModel2DData.criticalVelocitySoulsby(smd.d50, totaldepth);
            if (u_diff > 1.E-5) {
                final double Me = u_diff / Math.sqrt((PhysicalParameters.RHO_SEDIM - cmd.rho) / cmd.rho * PhysicalParameters.G * smd.d50);
                smd.bedload = alpha * cmd.totaldepth * Math.pow(smd.d50 / totaldepth, 1.2) * Math.pow(Me, nue);
                
                // nicht mehr transportieren als ueber dem nicht erodierbarem Horizont vohanden ist
                // die Begrenzung auf den morphologischen Zeitschritt (morphFactor) erfolgt zentral in SedimentModel2D.setBoundaryCondition
                smd.bedload = Math.min(Math.max(((smd.bottomslope - 1.) > smd.innerFrictionAngle) ? 1. : 0., cmd.cv) * Math.max(0., smd.zh - smd.z) * (1. - smd.porosity), smd.bedload);

                // dirctional bed load
                // in Richtung der Sohlschubspannung (enthaelt die Ablenkung durch die Sekundaerstroemung)
                final double normTauB = Math.hypot(cmd.tauBx, cmd.tauBy);
                smd.bedload *= cmd.cv;
                smd.bedloadVector[0] = smd.bedload * ((normTauB > 0.) ? cmd.tauBx / normTauB : cmd.u / cmd.cv);
                smd.bedloadVector[1] = smd.bedload * ((normTauB > 0.) ? cmd.tauBy / normTauB : cmd.v / cmd.cv);
            }
        }
        return smd.bedloadVector;
    }
}

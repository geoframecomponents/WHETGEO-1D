/*
  * GNU GPL v3 License
 *
 * Copyright 2020 Niccolo` Tubini
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

package org.geoframe.solvers.toreview;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Date;
import java.util.Map;

import org.geoframe.whetgeo1d.core.equationstate.EquationStateFactory.StateEquationModel;
import org.geoframe.closureequation.conductivitymodel.ConductivityEquationFactory.CE_MODEL;
import org.geoframe.closureequation.interfaceconductivity.SimpleInterfaceConductivityFactory.SIC_TYPE;
import org.geoframe.closureequation.closureequation.SoilWaterRetentionCurveFactory.SWRC_MODEL;
import org.geoframe.closureequation.conductivitymodel.UnsaturatedHydraulicConductivityTemperatureFactory.UHC_TEMPERATURE_MODEL;
import org.geoframe.whetgeo.WGTestCase;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.DiffusionBoundaryConditionType;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.RichardsBoundaryConditionType;
import org.geoframe.whetgeo1d.solvers.HeatAdvectionDiffusionSolver1D;
import org.hortonmachine.dbs.compat.ADb;
import org.hortonmachine.dbs.compat.EDb;
import org.hortonmachine.dbs.compat.objects.QueryResult;
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler;
import org.geoframe.whetgeo1d.io.Whetgeo1DOutputsHandler;
import org.hortonmachine.gears.utils.time.ETimeUtilities;

/**
 * Test the {@link TestHeatAdvectionDiffusionGpkg} module.
 * 
 * 
 * @author Niccolo' Tubini
 * @author Andrea Antonello (geopackage input/output adaption)
 */
public class TestHeatAdvectionDiffusionGpkg extends WGTestCase {

	public void testHeatAdvectionDiffusion() throws Exception {

		String startDate = "2003-01-01 00:00";
		String endDate = "2004-01-01 00:00";
		String inputsPath = getRes("/input/gpkg/HeatAdvectionDiffusion.gpkg");
		String outputsPath = getTmpPath("HeatAdvectionDiffusion_output", "gpkg");
		Files.deleteIfExists(Path.of(outputsPath));

		var topInternalEnergyBC = DiffusionBoundaryConditionType.TOP_DIRICHLET;
		var bottomInternalEnergyBC = DiffusionBoundaryConditionType.BOTTOM_DIRICHLET;
		var topRichardsBC = RichardsBoundaryConditionType.TOP_COUPLED;
		var bottomRichardsBC = RichardsBoundaryConditionType.BOTTOM_FREE_DRAINAGE;

		var precipTable = "timeseries_Precip";
		var airTTable = "timeseries_airT";
		var bottomTTable = "timeseries_bottomT_T0135";

		var inputsHandler = new Whetgeo1DInputsHandler(inputsPath);
		inputsHandler.read();

		HeatAdvectionDiffusionSolver1D solver = new HeatAdvectionDiffusionSolver1D();

		solver.z = inputsHandler.z;
		solver.spaceDeltaZ = inputsHandler.spaceDelta;
		solver.psiIC = inputsHandler.psi;
		solver.temperature = inputsHandler.temperatureIC;
		solver.controlVolume = inputsHandler.controlVolume;
		solver.soilParticlesDensity = inputsHandler.soilParticlesDensity;
		solver.thermalConductivitySoilParticles = inputsHandler.soilParticlesThermalConductivity;
		solver.specificThermalCapacitySoilParticles = inputsHandler.soilParticlesSpecificHeatCapacity;
		solver.ks = inputsHandler.Ks;
		solver.thetaS = inputsHandler.thetaS;
		solver.thetaR = inputsHandler.thetaR;
		solver.par1SWRC = inputsHandler.par1SWRC;
		solver.par2SWRC = inputsHandler.par2SWRC;
		solver.par3SWRC = inputsHandler.par3SWRC;
		solver.par4SWRC = inputsHandler.par4SWRC;
		solver.par5SWRC = inputsHandler.par5SWRC;
		solver.meltingTemperature = inputsHandler.meltingTemperature;
		solver.alphaSpecificStorage = inputsHandler.alphaSS;
		solver.betaSpecificStorage = inputsHandler.betaSS;
		solver.inEquationStateID = inputsHandler.equationStateID;
		solver.inParameterID = inputsHandler.parameterID;
		solver.closureEquationModel = new SWRC_MODEL[] { SWRC_MODEL.WATER_DEPTH, SWRC_MODEL.VAN_GENUCHTEN };

		solver.richardsEquationStateModel = new StateEquationModel[] { StateEquationModel.WATER_DEPTH, StateEquationModel.VAN_GENUCHTEN };
		solver.hydraulicConductivityModel = new CE_MODEL[] { null, CE_MODEL.MUALEM_VAN_GENUCHTEN };
		solver.interfaceHydraulicConductivityType = SIC_TYPE.MAX;
		solver.hydraulicConductivityTemperatureModel = UHC_TEMPERATURE_MODEL.NOTEMPERATURE;

		solver.internalEnergyEquationStateModel = new StateEquationModel[] { StateEquationModel.WATER_HEAT_CAPACITY, StateEquationModel.SOIL_HEAT_CAPACITY };
		solver.thermalConductivityModel = new CE_MODEL[] { CE_MODEL.WATER_THERMAL_CONDUCTIVITY, CE_MODEL.SOIL_THERMAL_CONDUCTIVITY_COSENZA };
		solver.interfaceThermalConductivityType = SIC_TYPE.MAX;
		solver.topRichardsBCType = topRichardsBC;
		solver.bottomRichardsBCType = bottomRichardsBC;
		solver.topInternalEnergyBCType = topInternalEnergyBC;
		solver.bottomInternalEnergyBCType = bottomInternalEnergyBC;
		solver.tTimeStep = 3600;
		solver.timeDelta = 3600;
		solver.newtonTolerance = Math.pow(10, -12);
		solver.nestedNewton = 1;
		solver.picardIteration = 1;
		solver.stationID = 135;

		try (inputsHandler;
			var topInternalEnergyBCIter = inputsHandler.iterateTimeseries(airTTable, startDate, endDate, 1000);
				var bottomInternalEnergyBCIter = inputsHandler.iterateTimeseries(bottomTTable, startDate, endDate,
						1000);
				var top_bot_RichardsBCIter = inputsHandler.iterateTimeseries(precipTable, startDate, endDate, 1000);
				var writer = new Whetgeo1DOutputsHandler(outputsPath, 50)) {

			writer.writeIntervalMinutes = 60 * 24; // write every day

			// two pairs of boundary conditions (Richards and internal energy), but the output
			// metadata holds one top and one bottom type: left empty
			writer.describe(inputsHandler, null, null);

			int iterCount = 0;
			while (topInternalEnergyBCIter.next()) {
				bottomInternalEnergyBCIter.next();
				top_bot_RichardsBCIter.next();

				long timestamp = topInternalEnergyBCIter.timestamp();
				solver.inInternalEnergyTopBC = Map.of(solver.stationID, topInternalEnergyBCIter.values());
				solver.inInternalEnergyBottomBC = Map.of(solver.stationID, bottomInternalEnergyBCIter.values());
				solver.inRichardsTopBC = Map.of(solver.stationID, top_bot_RichardsBCIter.values());
				solver.inRichardsBottomBC = Map.of(solver.stationID, top_bot_RichardsBCIter.values());
				solver.inCurrentDate = ETimeUtilities.INSTANCE.TIME_FORMATTER_UTC.format(new Date(timestamp));
				iterCount++;
				if (iterCount % 1000 == 0) {
					System.out.println(iterCount + ") Solving for timestamp: " + solver.inCurrentDate);
				}
				solver.solve();

				writer.timestamp = timestamp;
				writer.temperature = solver.outTemperatures;
				writer.theta = solver.outWaterContent;
				writer.heatFlux = solver.outHeatFlux;
				writer.error = solver.outErrorInternalEnergy;
				writer.waterSuction = solver.outWaterSuctions;
				writer.darcyVelocity = solver.outDarcyVelocity;
				writer.errorVolume = solver.outErrorVolume;
				writer.write();
			}

			// check average temperature, water_suction and theta for min and max eta values
			// through time in the output gpkg
			// TODO create a more meaningful testcase
			try (ADb db = EDb.GEOPACKAGE.getDb()) {
				db.open(outputsPath);
				String sql = """
						SELECT eta, avg(temperature), avg(water_suction), avg(theta)
						FROM geoframe_whetgeo1d_output_state
						WHERE eta = (SELECT min(eta) FROM geoframe_whetgeo1d_output_state)
						   OR eta = (SELECT max(eta) FROM geoframe_whetgeo1d_output_state)
						GROUP BY eta
						order by eta
						""";
				QueryResult result = db.getTableRecordsMapFromRawSql(sql, -1);
				assertEquals(-29.975, ((Number) result.data.get(0)[0]).doubleValue(), 0);
				assertEquals(-0.025, ((Number) result.data.get(1)[0]).doubleValue(), 0);
				assertEquals(285.1499999731842, ((Number) result.data.get(0)[1]).doubleValue(), 0.0001);
				assertEquals(285.85806352331406, ((Number) result.data.get(1)[1]).doubleValue(), 0.0001);
				assertEquals(-0.9397979718297476, ((Number) result.data.get(0)[2]).doubleValue(), 0.0001);
				assertEquals(-0.795455766638089, ((Number) result.data.get(1)[2]).doubleValue(), 0.0001);
				assertEquals(0.07543167132138487, ((Number) result.data.get(0)[3]).doubleValue(), 0.0001);
				assertEquals(0.09687384391267753, ((Number) result.data.get(1)[3]).doubleValue(), 0.0001);
			}
		}
	}

}

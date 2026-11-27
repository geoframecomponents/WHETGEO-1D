package org.geoframe.whetgeo;

import java.io.File;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.geoframe.whetgeo1d.io.Whetgeo1DOutputsHandler;
import org.hortonmachine.dbs.compat.ADb;
import org.hortonmachine.dbs.compat.EDb;
import org.hortonmachine.dbs.compat.IHMResultSet;
import org.hortonmachine.dbs.compat.IHMStatement;
import org.hortonmachine.gears.io.timedependent.OmsTimeSeriesIteratorReader;

import junit.framework.TestCase;

public abstract class WGTestCase extends TestCase {

	/**
	 * Set this system property to true to rewrite the reference output gpkgs from
	 * the current run instead of comparing against them, ex.
	 * {@code mvn test -Dtest=TestX -Dwhetgeo.updateReferences=true}.
	 */
	public static final String UPDATE_REFERENCES_PROPERTY = "whetgeo.updateReferences";

	/** Where the reference output gpkgs live in the source tree. */
	private static final String REFERENCES_FOLDER = "src/test/resources/output/";

	/** Relative tolerance of the reference comparison: the references come from this same code. */
	private static final double REFERENCE_TOLERANCE = 1e-10;

	/** Output table -> its key columns; the other columns of the reference are compared. */
	private static final Map<String, String[]> REFERENCE_TABLES = new LinkedHashMap<>();
	static {
		REFERENCE_TABLES.put(Whetgeo1DOutputsHandler.TABLE_OUTPUT_GRID, new String[] { "eta" });
		REFERENCE_TABLES.put(Whetgeo1DOutputsHandler.TABLE_OUTPUT_STATE, new String[] { "timestamp", "eta" });
		REFERENCE_TABLES.put(Whetgeo1DOutputsHandler.TABLE_OUTPUT_FLUX, new String[] { "timestamp", "eta_dual" });
		REFERENCE_TABLES.put(Whetgeo1DOutputsHandler.TABLE_OUTPUT_SCALARS, new String[] { "timestamp" });
	}

	protected String getRes(String name) throws Exception {
		URL url = this.getClass().getResource(name);
		if (url == null) {
			throw new Exception("Resource not found: " + name);
		}
		return Paths.get(url.toURI()).toString();
	}

	protected String getTmpPath(String prefix, String ext) throws Exception {
		File tempFile = Files.createTempFile(prefix, ext).toFile();
		String pathOutput = tempFile.getAbsolutePath();
		return pathOutput;
	}


	protected OmsTimeSeriesIteratorReader getTimeseriesReader( String inPath, String id, String startDate, String endDate,
			int timeStepMinutes ) throws URISyntaxException {
		OmsTimeSeriesIteratorReader reader = new OmsTimeSeriesIteratorReader();
		reader.file = inPath;
		reader.idfield = "ID";
		reader.tStart = startDate;
		reader.tTimestep = timeStepMinutes;
		reader.tEnd = endDate;
		reader.fileNovalue = "-9999";
		reader.initProcess();
		return reader;
	}

	/**
	 * Compare a run's output gpkg against a reference output gpkg in
	 * {@code /output/}: every row of the reference's grid, state, flux and scalars
	 * tables must be in the output with the same values, and the output must have no
	 * other rows.
	 *
	 * <p>
	 * With the {@value #UPDATE_REFERENCES_PROPERTY} system property set to true, the
	 * reference is rewritten from the output instead (trimmed by the filter).
	 *
	 * @param outputPath    the output gpkg of the run.
	 * @param referenceName the reference file name, ex. {@code Check_X.gpkg}.
	 * @param columnFilter  an SQL condition on the state and flux rows to keep, ex.
	 *                      to keep the reference small by checking the column only
	 *                      once a day; null to keep all of them.
	 */
	protected void assertOutputMatchesReference(String outputPath, String referenceName, String columnFilter)
			throws Exception {
		if (Boolean.getBoolean(UPDATE_REFERENCES_PROPERTY)) {
			writeReference(outputPath, REFERENCES_FOLDER + referenceName, columnFilter);
			System.out.println("Reference rewritten: " + REFERENCES_FOLDER + referenceName);
			return;
		}
		String referencePath = getRes("/output/" + referenceName);
		for (Map.Entry<String, String[]> entry : REFERENCE_TABLES.entrySet()) {
			String table = entry.getKey();
			String[] keys = entry.getValue();
			List<String> columns = valueColumns(referencePath, table, keys);
			if (columns == null) {
				continue; // the reference has no such table
			}
			boolean filtered = columnFilter != null && keys.length == 2;
			String sql = "SELECT " + String.join(" || '/' || ", keys) + ", " + String.join(", ", columns) + " FROM "
					+ table;
			Map<String, double[]> expected = readRows(referencePath, sql);
			Map<String, double[]> actual = readRows(outputPath, sql + (filtered ? " WHERE " + columnFilter : ""));
			assertEquals(table + " rows", expected.size(), actual.size());
			for (Map.Entry<String, double[]> row : expected.entrySet()) {
				double[] actualValues = actual.get(row.getKey());
				assertNotNull(table + " row " + row.getKey() + " missing", actualValues);
				double[] expectedValues = row.getValue();
				for (int i = 0; i < expectedValues.length; i++) {
					double e = expectedValues[i];
					assertEquals(table + "." + columns.get(i) + " at " + row.getKey(), e, actualValues[i],
							REFERENCE_TOLERANCE * Math.max(1.0, Math.abs(e)));
				}
			}
		}
	}

	/**
	 * Run a query whose first column is the row key and the others are values.
	 * NULL values are read as NaN.
	 */
	protected static Map<String, double[]> readRows(String gpkgPath, String sql) throws Exception {
		Map<String, double[]> rows = new LinkedHashMap<>();
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(gpkgPath);
			db.execOnConnection(conn -> {
				try (IHMStatement stmt = conn.createStatement(); IHMResultSet rs = stmt.executeQuery(sql)) {
					int count = rs.getMetaData().getColumnCount();
					while (rs.next()) {
						double[] values = new double[count - 1];
						for (int c = 2; c <= count; c++) {
							Object value = rs.getObject(c);
							values[c - 2] = value == null ? Double.NaN : ((Number) value).doubleValue();
						}
						rows.put(rs.getString(1), values);
					}
				}
				return null;
			});
		}
		return rows;
	}

	/** The columns of a table other than the id and the keys, or null if there is no such table. */
	private static List<String> valueColumns(String gpkgPath, String table, String[] keys) throws Exception {
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(gpkgPath);
			if (!db.hasTable(table)) {
				return null;
			}
			return db.execOnConnection(conn -> {
				List<String> columns = new ArrayList<>();
				try (IHMStatement stmt = conn.createStatement();
						IHMResultSet rs = stmt.executeQuery("PRAGMA table_info(" + table + ")")) {
					while (rs.next()) {
						String name = rs.getString(2);
						if (!name.equals("id") && !List.of(keys).contains(name)) {
							columns.add(name);
						}
					}
				}
				return columns;
			});
		}
	}

	/** Copy the output to the reference, keeping only the filtered state and flux rows. */
	private static void writeReference(String outputPath, String referencePath, String columnFilter) throws Exception {
		Path reference = Path.of(referencePath);
		Files.createDirectories(reference.getParent());
		// a fresh file, so it gets the usual permissions and not the temp file's ones
		Files.deleteIfExists(reference);
		Files.write(reference, Files.readAllBytes(Path.of(outputPath)));
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(referencePath);
			if (columnFilter != null) {
				for (String table : List.of(Whetgeo1DOutputsHandler.TABLE_OUTPUT_STATE,
						Whetgeo1DOutputsHandler.TABLE_OUTPUT_FLUX)) {
					db.executeInsertUpdateDeleteSql("DELETE FROM " + table + " WHERE NOT (" + columnFilter + ")");
				}
			}
			db.executeInsertUpdateDeleteSql("VACUUM");
		}
	}
}

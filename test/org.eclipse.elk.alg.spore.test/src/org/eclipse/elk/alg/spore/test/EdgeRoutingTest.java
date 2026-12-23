/*******************************************************************************
 * Copyright (c) 2026 Obeo and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.
 *
 * SPDX-License-Identifier: EPL-2.0
 *******************************************************************************/
package org.eclipse.elk.alg.spore.test;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

import org.eclipse.elk.alg.spore.options.SporeCompactionOptions;
import org.eclipse.elk.alg.spore.options.SporeMetaDataProvider;
import org.eclipse.elk.alg.spore.options.SporeOverlapRemovalOptions;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.data.LayoutMetaDataService;
import org.eclipse.elk.core.math.KVector;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.util.BasicProgressMonitor;
import org.eclipse.elk.graph.ElkBendPoint;
import org.eclipse.elk.graph.ElkEdge;
import org.eclipse.elk.graph.ElkEdgeSection;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;
import org.junit.runner.RunWith;
import org.junit.runners.Parameterized;
import org.junit.runners.Parameterized.Parameters;

/** Regression tests for self-loop routing. */
@RunWith(Parameterized.class)
public class EdgeRoutingTest {

    private static final double EPSILON = 0.000001;
    private final String algorithm;

    public EdgeRoutingTest(final String algorithm) {
        this.algorithm = algorithm;
    }

    @Parameters(name = "{0}")
    public static Iterable<Object[]> algorithms() {
        return Arrays.asList(new Object[][] {
            {SporeOverlapRemovalOptions.ALGORITHM_ID}, {SporeCompactionOptions.ALGORITHM_ID}
        });
    }

    @BeforeClass
    public static void registerOptions() {
        LayoutMetaDataService.getInstance().registerLayoutMetaDataProviders(
                new CoreOptions(), new SporeMetaDataProvider());
    }

    @Test
    public void selfLoopLeavesItsNode() {
        ElkNode graph = graph();
        ElkNode node = node(graph, 0, 0, 30, 30);
        ElkEdge loop = ElkGraphUtil.createSimpleEdge(node, node);
        layout(graph);
        List<KVector> route = points(loop);
        assertTrue("The loop needs an exterior route", route.size() > 2);
        assertTrue(route.stream().anyMatch(p -> p.y < node.getY() - EPSILON));
        assertEndpointsAndSegments(loop);
        assertInsideGraph(graph);
    }

    @Test
    public void multipleSelfLoopsAreDistinct() {
        ElkNode graph = graph();
        ElkNode node = node(graph, 0, 0, 30, 30);
        List<ElkEdge> loops = new ArrayList<>();
        for (int i = 0; i < 3; i++) {
            loops.add(ElkGraphUtil.createSimpleEdge(node, node));
        }
        layout(graph);
        for (int i = 1; i < loops.size(); i++) {
            assertFalse(sameRoute(points(loops.get(i - 1)), points(loops.get(i))));
            assertEndpointsAndSegments(loops.get(i));
        }
        assertInsideGraph(graph);
    }




    @Test
    public void selfLoopSpacingIsConfigurable() {
        ElkNode graph = graph();
        graph.setProperty(CoreOptions.SPACING_EDGE_NODE, 27.0);
        ElkNode node = node(graph, 0, 0, 30, 30);
        ElkEdge loop = ElkGraphUtil.createSimpleEdge(node, node);
        layout(graph);
        double top = points(loop).stream().mapToDouble(p -> p.y).min().getAsDouble();
        assertEquals(27, node.getY() - top, EPSILON);
    }

    @Test
    public void singleEdgesKeepTheirStraightRoute() {
        ElkNode graph = graph();
        ElkNode source = node(graph, 0, 0, 80, 20);
        ElkNode target = node(graph, 200, 100, 20, 70);
        ElkEdge edge = ElkGraphUtil.createSimpleEdge(source, target);
        layout(graph);
        assertEquals(2, points(edge).size());
        assertEndpointsAndSegments(edge);
    }


    @Test
    public void zeroSizeSelfLoopIsFiniteAndVisible() {
        ElkNode graph = graph();
        ElkNode node = node(graph, 0, 0, 0, 0);
        ElkEdge loop = ElkGraphUtil.createSimpleEdge(node, node);
        layout(graph);
        List<KVector> route = points(loop);
        assertTrue(route.stream().anyMatch(p -> p.distance(route.get(0)) > EPSILON));
        assertInsideGraph(graph);
    }



    @Test
    public void repeatedSelfLoopLayoutKeepsItsGeometry() {
        ElkNode graph = graph();
        ElkNode node = node(graph, 0, 0, 30, 30);
        ElkEdge loop = ElkGraphUtil.createSimpleEdge(node, node);
        layout(graph);
        List<KVector> expected = points(loop);
        double width = graph.getWidth();
        double height = graph.getHeight();
        for (int run = 0; run < 5; run++) {
            layout(graph);
            assertEquals(expected, points(loop));
            assertEquals(width, graph.getWidth(), EPSILON);
            assertEquals(height, graph.getHeight(), EPSILON);
        }
    }

    private ElkNode graph() {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, algorithm);
        graph.setProperty(CoreOptions.SPACING_NODE_NODE, 60.0);
        return graph;
    }

    private ElkNode node(final ElkNode graph, final double x, final double y,
            final double width, final double height) {
        ElkNode node = ElkGraphUtil.createNode(graph);
        node.setLocation(x, y);
        node.setDimensions(width, height);
        return node;
    }

    private void layout(final ElkNode graph) {
        new RecursiveGraphLayoutEngine().layout(graph, new BasicProgressMonitor());
    }

    private List<KVector> points(final ElkEdge edge) {
        List<ElkEdgeSection> sections = edge.getSections();
        assertEquals(1, sections.size());
        ElkEdgeSection section = sections.get(0);
        List<KVector> points = new ArrayList<>();
        points.add(new KVector(section.getStartX(), section.getStartY()));
        List<ElkBendPoint> bends = section.getBendPoints();
        for (ElkBendPoint bend : bends) {
            points.add(new KVector(bend.getX(), bend.getY()));
        }
        points.add(new KVector(section.getEndX(), section.getEndY()));
        return points;
    }

    private boolean sameRoute(final List<KVector> first, final List<KVector> second) {
        if (first.size() != second.size()) {
            return false;
        }
        for (int i = 0; i < first.size(); i++) {
            if (first.get(i).distance(second.get(i)) > EPSILON) {
                return false;
            }
        }
        return true;
    }

    private void assertEndpointsAndSegments(final ElkEdge edge) {
        List<KVector> route = points(edge);
        ElkNode source = ElkGraphUtil.getSourceNode(edge);
        ElkNode target = ElkGraphUtil.getTargetNode(edge);
        assertOnBorder(route.get(0), source);
        assertOnBorder(route.get(route.size() - 1), target);
        for (int i = 1; i < route.size(); i++) {
            KVector start = route.get(i - 1);
            KVector end = route.get(i);
            for (int step = 1; step < 100; step++) {
                KVector sample = start.clone().add(end.clone().sub(start).scale(step / 100.0));
                for (ElkNode node : Arrays.asList(source, target)) {
                    assertFalse("Route enters an endpoint node", sample.x > node.getX() + EPSILON
                            && sample.x < node.getX() + node.getWidth() - EPSILON
                            && sample.y > node.getY() + EPSILON
                            && sample.y < node.getY() + node.getHeight() - EPSILON);
                }
            }
        }
    }

    private void assertOnBorder(final KVector point, final ElkNode node) {
        assertTrue(point.x >= node.getX() - EPSILON && point.x <= node.getX() + node.getWidth() + EPSILON);
        assertTrue(point.y >= node.getY() - EPSILON && point.y <= node.getY() + node.getHeight() + EPSILON);
        assertTrue(Math.abs(point.x - node.getX()) < EPSILON
                || Math.abs(point.x - node.getX() - node.getWidth()) < EPSILON
                || Math.abs(point.y - node.getY()) < EPSILON
                || Math.abs(point.y - node.getY() - node.getHeight()) < EPSILON);
    }

    private void assertInsideGraph(final ElkNode graph) {
        List<ElkEdge> edges = graph.getContainedEdges();
        for (ElkEdge edge : edges) {
            for (KVector point : points(edge)) {
                assertTrue("Non-finite route", Double.isFinite(point.x) && Double.isFinite(point.y));
                assertTrue("Route outside graph", point.x >= -EPSILON && point.y >= -EPSILON
                        && point.x <= graph.getWidth() + EPSILON && point.y <= graph.getHeight() + EPSILON);
            }
        }
    }
}

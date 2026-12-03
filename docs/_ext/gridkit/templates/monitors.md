Monitor | Units | Description
--------|-------|------------
{% for monitor in component.monitors %}
`{{ monitor.name }}` | [{{ monitor.units }}] | {{ monitor.description }}
{% endfor %}

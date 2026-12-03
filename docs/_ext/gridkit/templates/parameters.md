Symbol | Units | JSON | Description
-------|-------|------|------------
{% for parameter in component.parameters %}
{% if parameter.symbol %}${{ parameter.symbol }}${% endif %} | {% if parameter.units %}[{{ parameter.units }}]{% endif %} | `{{ parameter.name }}` | {{ parameter.description }}
{% endfor %}
